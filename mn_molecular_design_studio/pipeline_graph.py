"""Versioned visual pipeline definitions; independent of the UI and GPU runners."""
from __future__ import annotations

import copy
import fcntl
import hashlib
import json
import math
import re
import uuid
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from mn_molecular_design_studio.binder_pipeline import (
    SEQUENCE_TARGET_STEPS, STRUCTURE_TARGET_INPUTS, TEMPLATE_IDR_STEPS, sequence_template_parameters,
)
from mn_molecular_design_studio.runtime import app_home
from mn_molecular_design_studio.pipeline_recipes import RECIPES
from mn_molecular_design_studio import screening_panel, screening_stages
from mn_molecular_design_studio.pipeline_template_sync import Gallery
from mn_molecular_design_studio.rfd4_proteina_input import (
    CUDA_FOLDING_LABEL, CUDA_FOLDING_WORKFLOW, CUDA_LABEL, CUDA_TASKS_EXCLUDED, CUDA_WORKFLOW,
    DESIGN_COUNT_DEFAULT, DESIGN_COUNT_MAX, DESIGN_CPU_DEFAULT, GENERATION_ONLY_LABEL, GENERATION_ONLY_WORKFLOW,
    MAX_MODEL_BATCH_SIZE, MAX_SEED, MODEL_COMPUTE_DEFAULTS,
    folding_sampling_overrides, parse_task_options, validate_cuda_option_support,
)
from mn_molecular_design_studio.workflow_modes import MODES, capability as workflow_capability
from mn_molecular_design_studio.docking_preparation_protocols import (
    DEFAULT_SCRUB_PROTOCOL, SCRUB_PROTOCOLS,
)

SCHEMA = "molecular-design-studio.graph.v1"
RFD4_ORIGINAL_DESIGN_NODES = frozenset({"rfd4", "rfd4_full", "rfd4_engine"})
RFD4_DESIGN_NODES = RFD4_ORIGINAL_DESIGN_NODES | {"rfd4_cuda", "rfd4_engine_cuda"}
RFD4_FOLDING_NODES = frozenset({"rfd4_fold", "rfd4_fold_cuda"})


def rfd4_node_options(kind: str, options_json: str) -> dict:
    options = parse_task_options(options_json)
    if kind == "rfd4_full":
        return {"refold": True, **options}
    if kind == "rfd4_engine":
        if options.get("refold", False) is not False:
            raise ValueError("Select the RFD4 design node that matches the requested refolding mode.")
        if options.get("apo") or options.get("reward_search") == "Best by refolding":
            raise ValueError("Use a separate prediction node for refolding after RFD4-Proteina Engine.")
        return {**options, "refold": False}
    if kind in {"rfd4_cuda", "rfd4_engine_cuda"}:
        refold = kind == "rfd4_cuda"
        validate_cuda_option_support(options, refold=refold)
        return {**options, "refold": refold}
    return {"refold": False, **options}


def field(name, label, default, *, kind="number", minimum=None, maximum=None, options=None, section="optional", help=None):
    return {"name": name, "label": label, "default": default, "type": kind, "section": section, **({"help": help} if help else {}),
            **({"min": minimum} if minimum is not None else {}),
            **({"max": maximum} if maximum is not None else {}),
            **({"options": options} if options else {})}


def _spec(key, label, category, description, *, output="backbone", accepts=None, workflow=None, fields=(), color="#427f68", formats=("pdb", "cif"), coldspot_support=None, output_metrics=()):
    return {"key": key, "label": label, "category": category, "description": description,
            "color": color, "workflow": workflow, "formats": list(formats),
            "inputs": [] if accepts is None else [{"id": "in", "label": "Target" if accepts == ["target"] else "MD segment" if key == "md_analysis" else "Results" if key == "results" else "Candidates", "accepts": accepts, "multiple": key == "results"}],
            "outputs": [] if output is None else [{"id": "out", "label": {"target": "Target", "backbone": "Backbones", "sequence": "Sequences", "prediction": "Predictions", "candidates": "Candidates", "molecule_task": "Molecules", "analysis": "Surface results", "md_trajectory": "Trajectory + topology", "md_analysis": "MD measurements"}.get(output, output), "type": output}],
            "fields": list(fields), **({"coldspot_support": coldspot_support} if coldspot_support else {}),
            **({"output_metrics": copy.deepcopy(list(output_metrics))} if output_metrics else {})}


COUNT = field(
    "num_designs", "Number of designs", 10, minimum=1, maximum=10000,
    help="How many design outputs to request from this generator node. This count is separate from any engine GPU batch size, which controls how many samples run together.",
)
LENGTH = field("binder_length", "Binder length", "60-100", kind="text")
STEPS = field("timesteps", "Diffusion steps", 50, minimum=1, maximum=1000)
SEED = field("seed", "Random seed", 0, minimum=0, maximum=2147483647)
RFD4_SEED = {**field("seed", "Random seed", None, minimum=0, maximum=MAX_SEED, section="basic"),
            "nullable": True, "integer": True}
SEQUENCES = field("sequences", "Sequences per backbone", 1, minimum=1, maximum=1000)
MSA = field("use_target_msa", "Use cached target MSA; fetch if missing", True, kind="boolean")
TEMPLATE = field("use_target_template", "Use target structure as template", True, kind="boolean", section="basic",
                 help="Use the connected target's coordinates for the target chains. The binder is refolded from its sequence. Turn this off for an untemplated refold.")

NODE_CATALOG = {
    "peptide_trap": _spec("peptide_trap", "Peptide Trap", "Design engine", "Retarget published β-strand clefts by sequence matching, threading and Rosetta interface redesign.", accepts=["target"], output="sequence", workflow="design.peptide_trap", fields=[
        field("target_sequence", "Target sequence / FASTA", "", kind="text", section="basic"),
        field("scaffold_ids", "Scaffold templates", ["C37", "C104.1"], kind="json", section="basic"),
        field("max_registers", "Maximum matching placements", 20, minimum=1, maximum=1000),
        field("designs_per_register", "Designs per placement", 1, minimum=1, maximum=100),
        field("design_repeats", "Rosetta design repeats", 2, minimum=1, maximum=5),
        field("relax_repeats", "Rosetta relaxation repeats", 2, minimum=1, maximum=5),
        field("max_backbone_rmsd", "Maximum template backbone RMSD (Å)", 2.0, minimum=0.1, maximum=10.),
        field("cpu_cores", "CPU cores", 4, minimum=1, maximum=256), SEED], formats=("pdb",)),
    "kejia_idr": _spec("kejia_idr", "Kejia IDR threading", "Design engine", "Thread a target sequence onto binder–peptide templates and refine peptide flexibility; connect ProteinMPNN and AlphaFold2 downstream.", accepts=["target"], workflow="design.kejia_idr", fields=[
        field("target_sequence", "Target fragment / single-record FASTA", "", kind="text", section="basic"),
        field("template_library", "Template source", "upload", kind="select", options=["upload", "walle", "walle2", "mini", "strand"], section="basic"),
        field("template_structure", "Uploaded template path", "", kind="text", section="basic"),
        field("binder_chain", "Binder chain", "A", kind="text"), field("peptide_chain", "Peptide chain", "B", kind="text"),
        field("max_templates", "Maximum library templates", 10, minimum=1, maximum=1000),
        field("flex_docking_repeats", "Flexible docking repeats per register", 3, minimum=1, maximum=100),
        field("min_seq_identity", "Minimum sequence identity", 0.0, minimum=0., maximum=1.),
        field("min_blosum", "Minimum BLOSUM score", -10.0, minimum=-100., maximum=100.),
        field("max_farep", "Maximum repulsive-energy increase", 10.0, minimum=0., maximum=10000.),
        field("keep_bidentates", "Retain template bidentate contacts", False, kind="boolean"),
        field("cpu_cores", "CPU cores", 4, minimum=1, maximum=256), SEED], formats=("pdb",)),
    "cofold_input": _spec("cofold_input", "Molecular inputs", "Cofolding input", "Connect inputs or choose saved molecules for the selected prediction task.", output="molecule_task", color="#758f84", fields=[
        field("task_type", "Prediction task", "protein_protein", kind="select", options=["protein", "protein_protein", "protein_ligand", "protein_dna", "protein_rna", "protein_macrocyclic"], section="basic"),
        field("target_protein_sequences", "Target protein sequence(s)", "", kind="text", section="basic", help="Enter one sequence per target chain. Separate chains with a colon or new line."),
        field("partner_protein_sequences", "Protein partner sequence(s)", "", kind="text", section="basic", help="Used for protein–protein and protein–macrocycle tasks. Separate partner chains with a colon or new line."),
        field("dna_sequences", "DNA sequence(s)", "", kind="text", section="basic", help="Enter DNA chains when using the protein–DNA task."),
        field("rna_sequences", "RNA sequence(s)", "", kind="text", help="Enter RNA chains when using the protein–RNA task."),
        field("ligand_input_type", "Ligand notation", "smiles", kind="select", options=["smiles", "ccd"], help="SMILES works across the broadest set of ligand-capable models; CCD-only inputs exclude models that accept SMILES only."),
        field("ligand_ccd_codes", "Ligand CCD code(s)", "", kind="text", help="One or more CCD component IDs, separated by colons or new lines."),
        field("ligand_smiles", "Ligand SMILES", "", kind="text", help="Enter one SMILES string per line."),
        field("compound_name", "Compound name", "", kind="text", help="Name for a manually entered ligand. Compound collections supply their own names."),
        field("compound_set_file", "Compound collection", "", kind="text", help="A Database compound snapshot. Each compound is predicted independently in one batch against the shared target."),
        field("sequence_file", "Sequence collection", "", kind="text", help="FASTA records or one sequence per line. Every record is one independent prediction; colon-separated chains within a record form one complex."),
        field("cyclic_partner", "Treat the protein partner as cyclic", False, kind="boolean", section="basic", help="Only engines with native cyclic-protein support are included in the macrocyclic template."),
        field("target_pdb", "Optional target PDB path", "", kind="text", help="Required by AlphaFold2 Initial Guess and BoltzGen Fold; optional as a target template for engines that support templates."),
        field("target_chain_id", "Target PDB chain ID", "A", kind="text", help="Single chain selected from the optional target PDB. Used by AlphaFold2 Initial Guess and BoltzGen Fold."),
    ]),
    "target": _spec("target", "Target Structure", "Target inputs", "Provide a shared PDB or mmCIF structure to connected steps. Choose interface residues in the design step.", output="target", color="#758f84", fields=[
        field("target_pdb", "Target structure", "", kind="text"), field("target_chains", "Target chains", "A", kind="text"),
        field("target_input", "Target input", "structure", kind="select", options=[*STRUCTURE_TARGET_INPUTS, "idr"]),
        field("target_sequence", "Target sequence", "", kind="text"),
        field("hotspots", "Hotspot residues", "", kind="text"), field("coldspots", "Coldspot residues", "", kind="text"),
        field("target_source_molecule_id", "Saved target molecule ID", "", kind="text"),
        field("target_source_structure_id", "Saved target structure ID", "", kind="text")]),
    "binder_context": _spec("binder_context", "Interface Constraints", "Target context", "Choose residues to contact or avoid on this branch of the pipeline.", accepts=["target"], output="target", color="#668d75", fields=[
        field("hotspots", "Hotspot override", "", kind="text", help="Leave empty to inherit the connected Target Structure hotspots."),
        field("coldspots", "Coldspot override", "", kind="text", help="Leave empty to inherit the connected Target Structure coldspots."),
        field("clear_unselected", "Clear inherited annotations when overrides are empty", False, kind="boolean", help="Enable this to explicitly pass no hotspots or coldspots when the corresponding override is blank.")]),
    "molecule_source": _spec("molecule_source", "Database selection", "Input", "Use a saved selection or choose matching targets and designs from Datasets.", output="sequence", color="#758f84", formats=("pdb", "cif"), fields=[
        field("source_run_dir", "Selection snapshot", "", kind="text"),
        field("grouped_inputs", "Grouped Dataset inputs", {}, kind="object")]),
    "run_source": _spec("run_source", "Run results", "Input", "Choose a saved Run output or explicitly select completed docking poses for protein–ligand analysis.", output="candidates", color="#758f84", fields=[field("run_reference", "Run output", "", kind="text"), field("selected_docking_poses", "Explicit docking pose selections", None, kind="json", section="basic")]),
    "design_source": _spec("design_source", "Successful project designs", "Input", "Selected filter-passing designs from a successful job in this project.", output="sequence", color="#758f84", fields=[field("source_run_dir", "Source run", "", kind="text")]),
    "generation_source": _spec("generation_source", "Generated project designs", "Input", "Select generated structures and sequences from a completed generator job in this project.", output="sequence", color="#758f84", formats=("pdb", "cif"), fields=[field("source_run_dir", "Generator run", "", kind="text")]),
    "project_design_source": _spec("project_design_source", "Existing project designs", "Input", "Select saved candidates from completed project jobs. Choose Complex Results to include historical predictions and protein–ligand complexes for manual analysis.", output="sequence", color="#758f84", formats=("pdb", "cif"), fields=[field("source_run_dir", "Source job", "", kind="text"), field("source_scope", "Source scope", "designs", kind="select", options=["designs", "complex_results"], section="basic")]),
    "rfd4": _spec("rfd4", "RFD4-Proteina", "Design engine", "Co-design sequence and structure. Set task, design count, binder length and sampling in this tile; the connected Target supplies the structure, selected chains and guided hotspot annotations. Advanced native inputs stay optional.", accepts=["target"], output="sequence", workflow="design.rfd4_proteina", fields=[
        field("task", "Design task", "protein_binder", kind="select", options=["protein_binder","cyclic_peptide_binder","nanobody","antibody","tcr","motif_scaffolding","enzyme","small_molecule_binder","dna_binder","rna_design","existing_structure","custom_conditions","score_structures","unconditional"], section="basic"),
        field("target_structure", "Input structure", "", kind="text", help="Usually inherited from the connected Target Structure tile."),
        field("input_mode", "Input method", "guided", kind="select", options=["guided","annotated_cif","condition_spec"], section="basic"),
        field("condition_spec", "Condition specification", "", kind="text", help="Native YAML or JSON for the Condition File input method."),
        field("input_files", "Input structure files (one path per line)", "", kind="text", help="Advanced: for annotated_cif mode, list one annotated CIF path per design. Structure scoring can also take multiple inputs."),
        field("options_json", "Task options (JSON)", "{}", kind="text", help="Advanced: multiline JSON matching RFD4 task options, including native refolding and optional motif, active-site, or ligand controls."),
        field("num_designs", "Designs per input", DESIGN_COUNT_DEFAULT, minimum=1, maximum=DESIGN_COUNT_MAX,
              section="basic", help="Design outputs requested for this target. Separate from RFD4's internal GPU batch size; distributed campaigns may execute the count as repeated jobs."),
        field("length_min", "Minimum length", 60, minimum=20, maximum=1024, section="basic"), field("length_max", "Maximum length", 120, minimum=20, maximum=1024, section="basic"),
        field("nsteps", "Sampling steps", 60, minimum=60, maximum=120, section="basic"), copy.deepcopy(RFD4_SEED),
        field("cpu_cores", "CPU Cores", DESIGN_CPU_DEFAULT, minimum=1, maximum=256)], formats=("cif",)),
    "rfd4_fold": _spec("rfd4_fold", "RFD4-Proteina Structure Prediction", "Structure prediction", "Fold supplied protein sequences or connected generated structures using RFD4 itself.", accepts=["sequence","prediction","target","molecule_task"], output="prediction", workflow="refolding.rfd4_proteina", fields=[
        field("protein_sequences", "Protein sequence(s) / FASTA", "", kind="text"), field("target_structure", "Input structure", "", kind="text"),
        field("num_designs", "Predictions per input", 1, minimum=1, maximum=DESIGN_COUNT_MAX),
        field("nsteps", "Sampling steps", 60, minimum=60, maximum=120),
        copy.deepcopy(RFD4_SEED),
        field("cpu_cores", "CPU Cores", DESIGN_CPU_DEFAULT, minimum=1, maximum=256),
        field("sampling_options", "Advanced sampling", {}, kind="object")], formats=("cif",)),
    "rfd3": _spec("rfd3", "RFdiffusion3", "Design engine", "Generate backbones only; sequence design and refolding are separate nodes.", accepts=["target"], workflow="design.rfdiffusion3", fields=[COUNT, LENGTH, STEPS, SEED], formats=("cif",)),
    "rfdiffusion": _spec("rfdiffusion", "RFdiffusion", "Design engine", "Generate binder backbones without running the bundled downstream pipeline.", accepts=["target"], workflow="design.rfdiffusion_classic", fields=[COUNT, LENGTH, STEPS], formats=("pdb",)),
    "genie3": _spec("genie3", "Genie3", "Design engine", "Generation only; connect sequence design and prediction nodes.", accepts=["target"], workflow="design.genie3", fields=[COUNT, LENGTH, SEED], formats=("pdb",)),
    "pxdesign": _spec("pxdesign", "PXDesign generator", "Design engine", "PXDesign generation only, with downstream steps chosen on the canvas.", accepts=["target"], workflow="design.pxdesign", fields=[COUNT, LENGTH, field("n_steps", "Diffusion steps", 400, minimum=1, maximum=2000)], formats=("cif",)),
    "bindcraft2": _spec("bindcraft2", "BindCraft2", "Design pipeline", "Complete design, MPNN refinement, validation and filtering workflow.", accepts=["target"], output="prediction", workflow="design.bindcraft2", fields=[field("num_designs", "Target number of final designs", 10, minimum=1, maximum=10000, help="BindCraft2 continues through its native design and filtering stages toward this final-design count, subject to its native trajectory limit."), LENGTH], color="#8268a2"),
    "bindcraft2_generator": _spec("bindcraft2_generator", "BindCraft2 Generator", "Design engine", "Run gradient design and emit only trajectories that pass the pre-ProteinMPNN gate. Select a binder format such as VHH; connect ProteinMPNN and structure prediction as separate steps.", accepts=["target"], output="sequence", workflow="design.bindcraft2_generator", fields=[field("num_designs", "Maximum gradient trajectories", 10, minimum=1, maximum=10000, help="Maximum independent gradient design tries. Only trajectories passing BindCraft2's pre-ProteinMPNN gate are emitted, so output designs can be fewer than this count."), LENGTH, field("modality", "Binder format", "binder", kind="select", options=["binder", "large_binder", "peptide", "cyclic_peptide", "VHH", "scFv", "Fab", "ARP", "multidomain", "homo_oligomer"], section="basic"), field("scaffold_edits", "VHH scaffold edit regions", "", kind="text", section="basic", help="Only used for VHH, scFv, Fab, or ARP scaffold modes. For VHH, the template supplies the default CDR edit regions.")], formats=("cif",)),
    "boltzgen": _spec("boltzgen", "BoltzGen", "Design pipeline", "Generation, inverse folding, refolding, analysis and filtering.", accepts=["target"], output="prediction", workflow="design.boltzgen", fields=[COUNT, LENGTH, field("budget", "Final selection budget", 10, minimum=1, maximum=10000)], color="#8268a2", formats=("cif",)),
    "boltzgen_generator": _spec("boltzgen_generator", "BoltzGen Generator", "Design engine", "Run BoltzGen's design stage only. Connect sequence redesign and structure prediction as separate steps.", accepts=["target"], output="sequence", workflow="design.boltzgen_generator", fields=[COUNT, LENGTH, field("task", "Design task", "protein", kind="select", options=["protein", "nanobody", "peptide", "cyclotide", "redesign"]), field("sampling_steps", "Sampling steps", 20, minimum=1, maximum=1000), field("hotspots", "Binding-site residues", "", kind="text"), field("non_binding_residues", "Non-binding residues override", "", kind="text", help="Leave empty to inherit coldspots from the connected Target block. BoltzGen maps these residues to its chain-local numbering.")], formats=("cif",)),
    "pxdesign_pipeline": _spec("pxdesign_pipeline", "PXDesign pipeline", "Design pipeline", "Bundled ProteinMPNN and AF2-IG evaluation; Extended also uses Protenix.", accepts=["target"], output="prediction", workflow="design.pxdesign", fields=[COUNT, LENGTH, field("preset", "Evaluation preset", "preview", kind="select", options=["preview", "extended"])], color="#8268a2"),
    "genie3_pipeline": _spec("genie3_pipeline", "Genie3 pipeline", "Design pipeline", "Bundled generation, inverse folding and structure evaluation.", accepts=["target"], output="prediction", workflow="design.genie3", fields=[COUNT, LENGTH, SEED], color="#8268a2"),
    "protpardelle": _spec("protpardelle", "Protpardelle-1C", "Design pipeline", "Bundled sampling, sequence design and ESMFold evaluation.", accepts=["target"], output="prediction", workflow="design.protpardelle_1c", fields=[COUNT, LENGTH, SEQUENCES], color="#8268a2"),
    "complexa": _spec("complexa", "Proteina-Complexa", "Design pipeline", "Native generation, filtering, evaluation and analysis workflow.", accepts=["target"], output="prediction", workflow="design.proteina_complexa", fields=[COUNT, LENGTH, SEED], color="#8268a2"),
    "complexa_generator": _spec("complexa_generator", "Proteina-Complexa Generator", "Design engine", "Generate backbone and sequence. Choose a target here or connect a Target block, then attach sequence design or prediction steps.", accepts=["target"], output="sequence", workflow="design.proteina_complexa_generate", formats=("pdb",), fields=[
        field("pipeline_task", "Design task", "protein_binder", kind="select", options=["protein_binder","ligand_binder","motif_ligand"]),
        field("target_pdb", "Target structure", "", kind="text"), field("target_chains", "Target chains", "", kind="text"),
        field("hotspots", "Hotspots", "", kind="text"), field("ligand", "Ligand", "", kind="text"), field("motif_atom_spec", "Motif atoms", "", kind="text"),
        field("num_designs", "Number of designs", 1, minimum=1, maximum=16),field("binder_length", "Binder length", "70-150", kind="text"),SEED]),
    "esm_binder": _spec("esm_binder", "ESMFold2 Binder Generator", "Design engine", "Generate miniprotein, scFv, or VHH binder sequences against one target chain. ESMFold2 structure prediction is part of the gradient-guided design loop; sequences and predicted complexes remain available for downstream MPNN redesign or independent structure prediction.", accepts=["target"], output="sequence", workflow="design.esmfold2_binder", fields=[field("num_designs", "Number of designs", 1, minimum=1, maximum=128, section="basic"), field("binder_type", "Binder type", "miniprotein", kind="select", options=["miniprotein", "scfv", "vhh"], section="basic"), field("binder_framework", "Framework", "auto", kind="select", options=["auto", "trastuzumab_framework_vhvl", "atezolizumab_framework_vhvl", "ocankitug_framework_vhvl", "caplacizumab_vhh", "ozoralizumab_tnf_vhh", "vobarilizumab_il6r_vhh", "custom"], section="basic"), field("binder_template", "Custom VHH masked template", "", kind="text"), field("binder_length", "Miniprotein length", 80, minimum=40, maximum=200), field("optimization_steps", "Optimization steps", 150, minimum=1, maximum=2000), SEED], color="#427f68"),
    "foundry_mpnn": _spec("foundry_mpnn", "Foundry MPNN", "Sequence design", "Redesign binder chains while preserving the target sequence.", accepts=["backbone"], output="sequence", workflow="sequence.foundry_mpnn", fields=[SEQUENCES, field("model_type", "MPNN model", "protein_mpnn", kind="select", options=["protein_mpnn", "ligand_mpnn"])], color="#a88845", formats=("cif",)),
    "ligandmpnn": _spec("ligandmpnn", "ProteinMPNN / LigandMPNN", "Sequence design", "Sequence design on PDB or CIF candidate backbones; keep target fixed.", accepts=["backbone", "sequence", "prediction"], output="sequence", workflow="sequence.ligandmpnn", fields=[SEQUENCES, field("model_type", "MPNN model", "protein_mpnn", kind="select", options=["protein_mpnn", "ligand_mpnn", "soluble_mpnn"]), field("sampling_temp", "Sampling temperature", 0.1, minimum=0.000001, maximum=2)], color="#a88845"),
    "sabr": _spec("sabr", "SAbR · Antibody CDR Annotation", "Antibody analysis", "Apply SAbR numbering to each connected antibody design and annotate CDR1, CDR2, and CDR3. This step passes the same structures and candidate metadata downstream.", accepts=["backbone", "sequence", "prediction", "candidates"], output="sequence", color="#54866c", fields=[
        field("chain_type", "Antibody chain type", "auto", kind="select", options=["auto", "H", "K", "L"]),
        field("mode", "Alignment mode", "sabr", kind="select", options=["sabr", "softalign"]),
        field("noise_level", "Reference backbone noise (Å)", 0.0, minimum=0.0, maximum=2.0),
    ]),
    "abmpnn": _spec("abmpnn", "AbMPNN · CDR Sequence Redesign", "Sequence design", "Redesign selected antibody CDRs using the connected SAbR annotation; keep the target, framework, and unselected CDRs fixed.", accepts=["backbone", "sequence", "prediction", "candidates"], output="sequence", workflow="sequence.abmpnn", fields=[
        field("sequences", "Sequences per design", 2, minimum=1, maximum=10000, section="basic"),
        field("redesign_cdr1", "Redesign CDR1", True, kind="boolean", section="basic"),
        field("redesign_cdr2", "Redesign CDR2", True, kind="boolean", section="basic"),
        field("redesign_cdr3", "Redesign CDR3", True, kind="boolean", section="basic"),
        field("sampling_temp", "Sampling temperature", 0.1, minimum=0.000001, maximum=1.0),
        field("omit_aas", "Amino acids to omit", "C", kind="text"),
        field("seed", "Random seed (0 = random)", 0, minimum=0, maximum=4294967295),
    ], color="#a88845", formats=("pdb", "cif")),
    "rf3": _spec("rf3", "RosettaFold3", "Structure prediction", "Refold designed target–binder complexes with Foundry RF3.", accepts=["sequence", "prediction", "molecule_task"], output="prediction", workflow="refolding.rf3", fields=[MSA, TEMPLATE], color="#477e9b", formats=("cif",)),
    "boltz2": _spec("boltz2", "Boltz-2", "Structure prediction", "Refold target–binder complexes with configurable target MSA and optional target template conditioning.", accepts=["sequence", "prediction", "molecule_task"], output="prediction", workflow="refolding.optimized_prediction", fields=[
        field("samples", "Samples per candidate", 1, minimum=1, maximum=5),
        field("num_recycles", "Recycles", 3, minimum=1, maximum=100),
        field("sampling_steps", "Diffusion steps", 200, minimum=1, maximum=1000),
        field("seed_count", "Number of seeds", 1, minimum=1, maximum=16),
        field("predict_affinity", "Predict small-molecule binding affinity", False, kind="boolean", section="basic",
              help="Use Molecular inputs in Protein–ligand complex mode with one ligand per prediction."),
        SEED, field("target_use_msa", "Use cached target MSA; fetch if missing", True, kind="boolean"),
        TEMPLATE,
    ], color="#477e9b", formats=("pdb", "cif")),
    "af3": _spec("af3", "AlphaFold3", "Structure prediction", "Refold target–binder candidates with MN Cofolding's AlphaFold3-family JAX runner. Select the official AF3 weights or another supported AF3-family parameter set.", accepts=["sequence", "prediction", "molecule_task"], output="prediction", workflow="refolding.optimized_prediction", fields=[
        field("model", "AF3-family parameter set", "alphafold3", kind="select", options=["alphafold3", "openfold3", "openbind0", "boltz2", "protenix2", "rosettafold3", "intellifold2", "opendde"], section="basic"),
        field("optimization_mode", "Optimization mode", "off", kind="select", options=["off", "exact", "fast", "big"], section="basic"),
        field("samples", "Samples per candidate", 1, minimum=1, maximum=5, section="basic"),
        field("num_recycles", "Recycles", 10, minimum=1, maximum=100),
        field("target_use_msa", "Use cached target MSA; fetch if missing", True, kind="boolean"),
        TEMPLATE,
        field("accept_alphafold3_terms", "Accept official AlphaFold3 weight terms", False, kind="boolean",
              help="Required only when the official AlphaFold3 weights are selected. Review those terms before enabling them."),
    ], color="#477e9b", formats=("cif",)),
    "af2": _spec("af2", "AlphaFold2 Initial Guess", "Structure prediction", "Initialize from a saved target–binder complex to check pose self-consistency. The Target only mode uses the target template and binder sequence without initializing binder coordinates.", accepts=["sequence", "prediction", "molecule_task"], output="prediction", workflow="refolding.af2_initial_guess", fields=[field("num_recycles", "Recycles", 3, minimum=1, maximum=30)], color="#477e9b"),
    "esmfold": _spec("esmfold", "ESMFold · binder alone", "Structure prediction", "Predict each designed binder without the target.", accepts=["sequence", "prediction"], output="prediction", workflow="refolding.esmfold_monomer", fields=[], color="#477e9b"),
    "filter": _spec("filter", "Filter candidates", "Analysis", "Set your own cutoffs on scores from earlier steps. Use the Pass, Fail, and Unresolved outputs to route candidates. Unresolved includes cases where a decision requires a missing measurement.", accepts=["backbone", "sequence", "prediction", "candidates"], output="candidates", color="#9a7854", fields=[
        field("passing_only", "Require an explicit native filter pass", False, kind="boolean"), field("metric", "Threshold measurement", "", kind="text"), field("operator", "Comparison", ">=", kind="select", options=[">=", "<=", ">", "<", "between"]), field("threshold", "Threshold (only used with a measurement)", 0.7), field("threshold_max", "Upper bound (for between)", 1.0), field("rule_logic", "Combine criteria", "all", kind="select", options=["all", "any"]), field("limit", "Shortlist per comparable protocol (0 = all)", 0, minimum=0, maximum=100000), field("higher_is_better", "Higher scores rank first", True, kind="boolean"),
        field("required_metrics", "Required finite measurements", [], kind="json"),
        field("rules", "Additional threshold rules", [], kind="json", help='List of {"field": "...", "operator": ">=", "value": ...}. All rules must pass.'),
        field("ranking_metric", "Ranking measurement (blank = threshold measurement)", "", kind="text"),
        field("quantile", "Keep top fraction within comparable protocols (0 = disabled)", 0.0, minimum=0, maximum=1),
        field("quantile_parent_based", "Apply quantile separately per parent backbone", False, kind="boolean"),
        field("manual_ids", "Manually selected candidate IDs (optional)", [], kind="json"),
        field("diversity_field", "Cluster measurement (optional)", "", kind="text"),
        field("max_per_cluster", "Maximum selected per cluster", 1, minimum=1, maximum=100000)]),
    "surface_analysis": _spec("surface_analysis", "Protein Surface Analysis", "Analysis", "Run PeSTo, ScanNet, Surf2Spot, and MaSIF-seed against one target and compare predicted PPI and hotspot residues.", accepts=["target"], output="analysis", workflow="detection.surface_analysis", color="#397b5b", formats=("pdb",), fields=[
        field("chain_ids", "Target chains", [], kind="json"),
        field("pesto_interface", "PeSTo interface class", "protein", kind="select", options=["protein", "dna_rna", "ion", "ligand", "lipid"]),
        field("scannet_mode", "ScanNet prediction mode", "interface", kind="select", options=["interface", "epitope", "idp"]),
        field("scannet_use_msa", "Use MSA with ScanNet", False, kind="boolean"),
        field("masif_chain_id", "MaSIF-seed chain", "", kind="text")]),
    "md_source": _spec("md_source", "Saved MD run", "Input", "Choose production trajectories from MD Results. Each trajectory uses its matching topology on the workstation that holds the files.", output="md_trajectory", formats=(), fields=[
        field("source_run_dir", "Source MD job", "", kind="text", section="basic"),
        field("option_id", "Recorded production segment", "", kind="text", section="basic"),
        field("topology_relative_path", "Matching topology", "", kind="text", section="basic"),
        field("md_selections", "Selected trajectories", [], kind="json", section="basic")]),
    "md_analysis": _spec("md_analysis", "MD Analysis", "Analysis", "Run streamed protein-aligned RMSD, protein/ligand RMSF, radius of gyration and classified ligand interactions. Outputs remain attached to the exact source study, trajectory and sampling window.", accepts=["md_trajectory"], output="md_analysis", workflow="ligand.md.analysis", formats=(), fields=[
        field("ligand_selection", "Ligand atom selection (MDTraj)", "", kind="text", section="basic"),
        field("protein_selection", "Protein atom selection (MDTraj)", "protein", kind="text", section="basic"),
        field("stride", "Frame stride", 1, minimum=1, maximum=100000, section="basic"),
        field("start_ns", "Window start (ns)", 0., minimum=0., section="basic"),
        field("end_ns", "Window end (ns, blank for last frame)", "", kind="text", section="basic"),
        field("contact_cutoff_angstrom", "Geometric contact cutoff (Å)", 4.5, minimum=.1, maximum=20.),
        field("pbc_mode", "Periodic-boundary handling", "auto", kind="select", options=["auto", "require", "none"]),
        field("dcd_frame_interval_ps", "DCD timing override: interval (ps)", "", kind="text"),
        field("dcd_first_time_ps", "DCD timing override: first frame (ps)", "", kind="text"),
        field("ligand_formal_charges_json", "Ligand formal charges by atom name (optional JSON)", "", kind="text",
              help='For known topology atom identities, enter e.g. {"N1": 1, "O2": -1}. Leave blank to use explicit topology charges.'),
        field("run_plip", "Run PLIP on the selected dry frames", False, kind="boolean"),
        field("run_pandamap", "Run PandaMap on the selected dry frames", False, kind="boolean"),
        field("chunk_size", "Frames per chunk", 100, minimum=1, maximum=10000),
        field("cpu_cores", "CPU worker limit (0 uses Studio settings)", 0, minimum=0, maximum=256)]),
    "results": _spec("results", "Results & comparison", "Results", "Collect candidate structures, measurements and linked runs from connected branches.", accepts=["backbone", "sequence", "prediction", "candidates", "analysis", "md_analysis", "md_trajectory"], output=None, color="#5d7b6c", fields=[
        field("attach_surface_predictions", "Attach surface predictions to the Dataset structure", False, kind="boolean"),
        field("publish_screening", "Add final docking and interaction results to Data Browser", True, kind="boolean"),
        field("publish_benchmark_refolds", "Save representative benchmark refolds to Data Browser", False, kind="boolean"),
        field("selected_filter_rows_only", "Only collect passing rows from the Pass connection", False, kind="boolean",
              help="The filter keeps its full review table. Failed and unresolved rows can go to separate Results steps.")]),
    "ipsae": _spec("ipsae", "ipSAE & Structure Analysis", "Analysis", "Analyze saved candidate structures and any saved PAE matrices, then pass measured evidence forward with candidate identity and provenance intact. Pairwise PAE enables ipSAE, directional i_pAE, and i_pDAE. Separate design and cofold complexes enable both binder-fitted shape RMSD and target-aligned binder-pose RMSD. RFD4 native target-aligned refold RMSD remains separately attributed to RFD4. No prediction is launched.", accepts=["backbone", "sequence", "prediction", "candidates"], output="candidates", workflow="analysis.ipsae", color="#9a7854", fields=[field("pae_cutoff", "ipSAE PAE cutoff (Å)", 10., minimum=0., maximum=100., help="Used only for candidates with a saved pairwise PAE matrix."), field("dist_cutoff", "Directional i_pAE contact distance (Å)", 10., minimum=0., maximum=100., help="Cα contact distance for PAE-derived i_pAE measurements."), field("ipdae_contact_cutoff", "i_pDAE contact cutoff (Å)", 8., minimum=0., maximum=100., help="Cα contact cutoff used by the BindCraft2-definition i_pDAE recalculation."), field("structure_contact_cutoff", "Interface contact distance (Å)", 4., minimum=0., maximum=100., help="Heavy-atom distance for structure contacts and designed-interface preservation."), field("hotspot_contact_cutoff", "Hotspot contact distance (Å)", 5., minimum=0., maximum=100., help="Heavy-atom distance used only when target hotspot residues are annotated." )]),
    "rosetta_metrics": _spec("rosetta_metrics", "Rosetta Interface Analysis", "Analysis", "Calculate PyRosetta interface, packing, SASA, hydrogen-bond, and binder surface metrics.", accepts=["prediction"], output="prediction", workflow="analysis.rosetta", color="#9a7854", fields=[]),
    "refold_select": _spec("refold_select", "Select best refold", "Collection",
        "Forward one structure per prediction input using the engine's rank or confidence. Connect its output to analysis and acceptance.",
        accepts=["prediction"], output="prediction", color="#6b806e"),
}

# Active-learning docking is represented as ordinary editable canvas nodes.
# Its feedback edge is marked in the graph and executed by the dedicated
# controller; the generic DAG runner must not try to schedule these nodes.
_ACTIVE_STATE = "active_learning_state"
SCREENING_FEEDBACK = ("active_select", "out", "active_docking", "next_batch")
SCREENING_WIRES = (
    ("active_seed", "out", "active_docking", "seed"),
    ("active_target", "out", "active_docking", "receptor"),
    ("active_docking", "out", "active_accumulate", "in"),
    ("active_accumulate", "out", "active_decision", "in"),
    ("active_decision", "continue", "active_binder_rule", "in"),
    ("active_binder_rule", "out", "active_train", "in"),
    ("active_train", "out", "active_predict", "model"),
    ("active_predict", "out", "active_select", "predictions"),
    ("active_library", "out", "active_predict", "library"),
    ("active_library", "out", "active_select", "library"),
    ("active_decision", "finish", "active_results", "in"),
    SCREENING_FEEDBACK,
)
SCREENING_STAGES = frozenset(kind for source, _, target, _ in SCREENING_WIRES for kind in (source, target))


def _screening_wire(edge, stages):
    return (stages.get(edge.get("source")), edge.get("sourceHandle", "out"),
            stages.get(edge.get("target")), edge.get("targetHandle", "in"))


def is_screening_graph(graph):
    return (graph.get("template_id") == "unidock_active_learning"
            or any(node["data"]["kind"] in SCREENING_STAGES for node in graph["nodes"]))


def screening_graph_issues(graph):
    """Check that a drawn graph matches the workflow the round controller executes."""
    stages = {node["id"]: node["data"]["kind"] for node in graph["nodes"]
              if node["data"]["kind"] in SCREENING_STAGES}
    kinds = set(stages.values())
    issues = []
    if len(stages) != len(kinds):
        issues.append("Keep one of each screening stage.")
    missing = SCREENING_STAGES - kinds
    if missing:
        issues.append("Add " + ", ".join(sorted(NODE_CATALOG[kind]["label"] for kind in missing)) + ".")
    wired = [_screening_wire(edge, stages) for edge in graph["edges"]
             if edge["source"] in stages and edge["target"] in stages]
    if len(set(wired)) != len(wired) or set(wired) - set(SCREENING_WIRES):
        issues.append("Remove duplicate or unsupported screening connections.")
    for wire in SCREENING_WIRES:
        source, out, target, inlet = wire
        if wire not in wired and source in kinds and target in kinds:
            output = next(port["label"] for port in NODE_CATALOG[source]["outputs"] if port["id"] == out)
            destination = next(port["label"] for port in NODE_CATALOG[target]["inputs"] if port["id"] == inlet)
            issues.append(f"Connect {NODE_CATALOG[source]['label']} / {output} to {NODE_CATALOG[target]['label']} / {destination}.")
    return issues


def restore_screening_connections(graph):
    """Rebuild the controller's fixed wires using the existing stage IDs."""
    by_kind = {node["data"]["kind"]: node["id"] for node in graph["nodes"]}
    if set(by_kind) != SCREENING_STAGES or len(graph["nodes"]) != len(by_kind):
        raise ValueError("Add all screening stages to restore their connections.")
    edges = [{"id": f"edge-active-{index}", "source": by_kind[source], "sourceHandle": out,
              "target": by_kind[target], "targetHandle": inlet,
              **({"loop_back": True} if (source, out, target, inlet) == SCREENING_FEEDBACK else {})}
             for index, (source, out, target, inlet) in enumerate(SCREENING_WIRES)]
    return {**graph, "edges": edges}


NODE_CATALOG.update({
    "complex_analysis": _spec("complex_analysis", "Complex Analysis", "Collection",
        "Open exact saved complexes for comparison and analysis. Accepted-only requires a completed scientific policy; manual selection keeps acceptance separate. Rejected and unresolved designs remain in Results. Connect Biotite Interface, Interface Clustering or ligand tools after this node.",
        accepts=["candidates", "sequence", "prediction"], output="candidates", fields=[
            field("entry_mode", "Analysis entry", "accepted_only", kind="select", options=["accepted_only", "manual_selection"], section="basic"),
            field("selected_candidate_ids", "Explicit candidate IDs (manual entry only)", [], kind="json", section="basic")]),
    "active_library": _spec("active_library", "Compound library", "Active learning", "Use a registered external library's packed fingerprints for prediction and random exploration. The initial centroid sample has its own independent source. Compound rows remain in external files; only docked batches are materialized.", output=_ACTIVE_STATE, color="#3879a8", formats=(), fields=[
        field("library_id", "Registered library ID", "", kind="text", section="basic"),
        field("feature_manifest", "Fingerprint manifest", "", kind="text", section="basic"),
        # Retained only so older saved drafts can migrate this value to the seed input.
        field("centroid_manifest", "Legacy centroid manifest", "", kind="text", section="legacy"),
    ]),
    "active_target": _spec("active_target", "Receptor", "Active learning", "Select an imported receptor structure and define the docking box for this study.", output=_ACTIVE_STATE, color="#758f84", formats=("pdb",), fields=[
        field("target_pdb", "Saved receptor structure", "", kind="text", section="basic"),
        field("target_name", "Receptor name", "", kind="text", section="basic"),
        field("align_longest_axis_to_x", "Align reference ligand longest axis to X", False, kind="boolean", section="basic"),
        field("alignment_ligand_sdf", "Reference ligand SDF for axis alignment", "", kind="text", section="basic"),
        field("reference_ligand_sdf", "Reference ligand SDF for docking mode", "", kind="text", section="basic",
              help="Hybrid mode uses both the receptor and this bound/reference ligand. Ligand-based mode uses the ligand as its placement reference. The imported THRα target preselects its co-crystal ligand."),
        field("center_x", "Box center X (Å)", 0.0, minimum=-500, maximum=500, section="basic"),
        field("center_y", "Box center Y (Å)", 0.0, minimum=-500, maximum=500, section="basic"),
        field("center_z", "Box center Z (Å)", 0.0, minimum=-500, maximum=500, section="basic"),
        field("size_x", "Box size X (Å)", 25.0, minimum=1, maximum=60, section="basic"),
        field("size_y", "Box size Y (Å)", 25.0, minimum=1, maximum=60, section="basic"),
        field("size_z", "Box size Z (Å)", 25.0, minimum=1, maximum=60, section="basic"),
    ]),
    "active_seed": _spec("active_seed", "Random centroid seed", "Active learning", "Choose a registered centroid dataset and dock a reproducible random sample for the first training round. This source can differ from the full screening library; fingerprint settings must be compatible.", output=_ACTIVE_STATE, color="#3985a7", fields=[
        field("library_id", "Centroid source library ID", "", kind="text", section="basic"),
        field("centroid_manifest", "Centroid manifest", "", kind="text", section="basic"),
        field("sample_size", "Initial compounds", 10000, minimum=1, section="basic"),
        field("sampling_seed", "Sampling seed", 42, minimum=0, maximum=2147483647, section="basic"),
    ]),
    "active_docking": _spec("active_docking", "Docking", "Active learning", "Dock each selected round with the chosen engine, splitting the round across selected Studio computers. The initial centroid sample sets the first round size; the selection node sets later round sizes.", accepts=[_ACTIVE_STATE], output=_ACTIVE_STATE, color="#427f68", fields=[
        field("engine", "Docking engine", "UniDock Pro", kind="select", options=["UniDock Pro"], section="basic",
              help="The active-learning controller currently connects UniDock Pro. Other engines need their score and output adapters before they can run in this loop."),
        field("scrub_protocol", "Ligand-preparation protocol", DEFAULT_SCRUB_PROTOCOL, kind="select",
              options=list(SCRUB_PROTOCOLS), section="basic",
              help="Preparation path: SMILES → RDKit 3D starting structure → MolScrub pH-dependent acid/base preparation and ETKDG conformer/minimization → Meeko PDBQT → Uni-Dock Pro. Acid/base preparation stays enabled; pH defaults to 7.4 and tautomers are skipped. In the same 10,000-molecule preparation benchmark (docking excluded), 0.1.0 took 94.8 s (104.5 PDBQT/s), 0.3.0 defaults took 317.8 s (31.2/s), and 0.3.0 matched settings took 201.8 s (49.1/s). All used MMFF94s; the modes differ in version, conformer count, and force-field iterations."),
        field("scrub_ph", "Ligand preparation pH", 7.4, minimum=0.0, maximum=14.0, section="basic"),
        field("scrub_skip_tautomer", "Skip tautomer enumeration", True, kind="boolean", section="basic"),
        field("cleanup_preparation", "Remove batch preparation files after docking", True, kind="boolean", section="basic",
              help="Preparation runs in temporary scratch. Enable this to skip copying preparation intermediates to worker workdirs. Scores and logs remain available."),
        field("cleanup_after_round", "Prune worker files after each round", True, kind="boolean", section="basic",
              help="For a new run, remove bulky worker outputs after the cumulative winning poses and score table are saved, including in the final round. Disable this to keep worker copies for debugging."),
        field("score_field", "Score field", "vina_score", kind="text", section="basic"),
        field("score_units", "Score units", "kcal/mol", kind="text", section="basic", help="Declare the units for the selected scoring function, or use unitless."),
        field("score_direction", "Score ranking", "Lower is better", kind="select", options=["Lower is better", "Higher is better"], section="basic"),
        field("batch_size", "Maximum compounds in later rounds (0 = no cap)", 0, minimum=0, section="basic",
              help="Optional cap for active-selection batches after the first round. By default, later rounds use the configured percentage of the initial centroid sample. Large rounds are split into UniDock Pro-sized launches on each selected computer."),
        field("worker_batch_size", "Compounds per distributed batch", 2000, minimum=1, maximum=150000, section="basic",
              help="Studio items per batch: for 1,000 compounds and 10 per batch, 100 independent batches are distributed across the selected computers and GPUs. Preparation and docking run on that worker. Separate from an engine's internal GPU batch size; up to 150,000 compounds per launch."),
        field("docking_mode", "UniDock Pro docking mode", "hybrid", kind="select",
              options=["classic", "ligand_based", "hybrid"], section="basic",
              help="Classic is structure-based (receptor only). Ligand-based uses the reference ligand. Hybrid uses both receptor and reference ligand. This is separate from Search effort."),
        field("search_mode", "UniDock Pro search effort", "balance", kind="select", options=["fast", "balance", "detail"], section="basic",
              help="Search effort is independent of docking mode. Balance is the selected effort for this study."),
        field("num_modes", "Docking poses retained per compound during scoring", 1, minimum=1, maximum=20, section="basic"),
        field("worker_nodes", "Compute computers", [], kind="json", section="basic", help="Select the organizer and available compute computers. Their UniDock Pro batches run in parallel through each computer's Studio scheduler."),
        field("ssh_user", "SSH user", "compute", kind="text", section="basic"),
    ]),
    "active_accumulate": _spec("active_accumulate", "Accumulate docking results", "Active learning", "Merge every completed docking round, keep the best configured score per source library and stable compound ID, and sort the cumulative table using the docking node's ranking direction. Source namespaces preserve distinct compounds when two libraries reuse an ID. Snapshot the top ranks for comparison with the previous cumulative ranking. Keep poses only for the best-ranked compounds.", accepts=[_ACTIVE_STATE], output=_ACTIVE_STATE, color="#668d75", fields=[
        field("retained_pose_count", "Keep poses for the best unique compounds", 1000, minimum=0, maximum=1000000, section="basic", help="Set the campaign-wide pose limit before launch. After each round, keep one winning pose per distinct canonical isomeric SMILES up to this limit. Zero keeps scores only when worker cleanup is enabled. The full score table remains available for training and Results."),
    ]),
    "active_binder_rule": _spec("active_binder_rule", "Binder labeling rule", "Active learning", "Recalculate binder labels on the cumulative docked dataset before each training round. Change the binder percentage logarithmically from the starting percentage to the final percentage across the selected rounds; keep the final percentage afterwards. Label the best-scoring percentage using the ranking direction declared by the docking node.", accepts=[_ACTIVE_STATE], output=_ACTIVE_STATE, color="#668d75", fields=[
        field("binder_percent_start", "Starting binder percentage", 10.0, minimum=0.001, maximum=100, section="basic"),
        field("binder_percent_target", "Final binder percentage", 0.01, minimum=0.001, maximum=100, section="basic"),
        field("tightening_rounds", "Rounds to reach final percentage", 10, minimum=1, maximum=100, section="basic"),
    ]),
    "active_train": _spec("active_train", "Train OpenVS-style neural network", "Active learning", "Train a binary classifier on 1024-bit Morgan fingerprints using the OpenVS dense architecture: three hidden layers of 3000 nodes and dropout 0.5.", accepts=[_ACTIVE_STATE], output=_ACTIVE_STATE, color="#a88845", fields=[
        field("hidden_nodes", "Nodes per hidden layer", 3000, minimum=1, maximum=20000, section="basic"),
        field("dropout", "Dropout", 0.5, minimum=0, maximum=0.9, section="basic"),
        field("epochs", "Training epochs", 20, minimum=1, maximum=500, section="basic"),
        field("training_batch_size", "Training batch size", 5000, minimum=1, maximum=100000, section="basic"),
    ]),
    "active_predict": _spec("active_predict", "Predict compound library", "Active learning", "Stream through the registered fingerprint shards and write only compound ID plus model probability; do not copy the whole library into Studio's molecule database.", accepts=[_ACTIVE_STATE], output=_ACTIVE_STATE, color="#8268a2", fields=[
        field("prediction_batch_size", "Prediction batch size", 10000, minimum=1, maximum=100000, section="basic"),
    ]),
    "active_select": _spec("active_select", "Select predicted hits and random compounds", "Active learning", "Select high-probability undocked compounds plus a uniform random exploration sample from the remaining external library. The combined next-round batch is a percentage of the actual initial centroid sample.", accepts=[_ACTIVE_STATE], output=_ACTIVE_STATE, color="#8268a2", fields=[
        field("next_round_seed_fraction_percent", "Next-round batch (% of initial centroid sample)", 50.0, minimum=1, maximum=100, section="basic"),
        field("predicted_fraction_percent", "Next round from top predictions (%)", 80.0, minimum=0, maximum=100, section="basic"),
    ]),
    "active_decision": _spec("active_decision", "Stopping decision", "Active learning", "After accumulating and reordering all docking rounds, compare the top N cumulative scores with the previous round's cumulative top N. Compare the score at each rank using the score units declared by the docking node. Stop after the selected number of stable comparisons, when the library is exhausted, or at the optional iteration limit.", accepts=[_ACTIVE_STATE], output=_ACTIVE_STATE, color="#bd8d42", fields=[
        field("top_n", "Top ranks compared", 100, minimum=1, maximum=100000, section="basic"),
        field("score_tolerance", "Stable score change", 0.05, minimum=0, maximum=100, section="basic", help="Use the units declared by the docking node for its selected score field."),
        field("stable_rounds", "Stable rounds before stopping", 3, minimum=1, maximum=100, section="basic"),
        field("max_iterations", "Maximum iterations (0 = unlimited)", 0, minimum=0, maximum=100000, section="basic"),
    ]),
    "active_results": _spec("active_results", "Active learning results", "Results", "All compound scores, IDs, SMILES, round history, models and retained poses stay in external campaign files. Intermediate rounds and ordinary campaign completion never import compound records into Database. Use the Results page for an explicit exact-ID selection or reviewed top-ranked import. Historical final import limits are retained for compatibility and are not applied automatically.", output=None, accepts=[_ACTIVE_STATE], color="#427f68", formats=(), fields=[
        field("final_database_import_limit", "Legacy final import limit (not applied automatically)", 0,
              minimum=0, maximum=1000, section="basic",
              help="Retained for saved-graph compatibility. Completion never imports from this value; make a separate selection from Results. Full scores, poses and files stay available externally."),
    ]),
})
for _kind, _ports in {
    "active_docking": (("seed", "Initial centroid sample"), ("receptor", "Receptor"), ("next_batch", "Next-round batch")),
    "active_predict": (("model", "Trained model"), ("library", "Screening library")),
    "active_select": (("predictions", "Ranked predictions"), ("library", "Random exploration library")),
}.items():
    NODE_CATALOG[_kind]["inputs"] = [
        {"id": identifier, "label": label, "accepts": [_ACTIVE_STATE]} for identifier, label in _ports
    ]
NODE_CATALOG["active_decision"]["outputs"] = [
    {"id": "continue", "label": "Continue", "type": _ACTIVE_STATE},
    {"id": "finish", "label": "Stop", "type": _ACTIVE_STATE},
]
for _kind, _label in {
    "active_seed": "Initial centroid sample", "active_target": "Receptor",
    "active_library": "Screening library", "active_docking": "Docked batch scores",
    "active_accumulate": "Cumulative scores", "active_binder_rule": "Training labels",
    "active_train": "Trained model", "active_predict": "Ranked predictions",
    "active_select": "Next-round batch",
}.items():
    NODE_CATALOG[_kind]["outputs"][0]["label"] = _label
for _kind, _label in {
    "active_accumulate": "Docked batch scores", "active_decision": "Cumulative scores",
    "active_binder_rule": "Continue screening", "active_train": "Training labels",
    "active_results": "Final screening state",
}.items():
    NODE_CATALOG[_kind]["inputs"][0]["label"] = _label
for _kind in SCREENING_STAGES:
    # The unified canvas exposes these stages. The legacy block editor keeps
    # using the complete recipe it knows how to lay out and connect.
    NODE_CATALOG[_kind]["hidden"] = True
    NODE_CATALOG[_kind]["screening_stage"] = True
NODE_CATALOG["complexa_generator"]["inputs"][0]["optional"] = True

from mn_molecular_design_studio.quality_tools import TOOLS as QUALITY_TOOLS
for _key, _profile in QUALITY_TOOLS.items():
    _fields = []
    if _key in {"sequence_qc", "pep_patch"}:
        _fields.append(field("ph", "pH", 7.4, minimum=0., maximum=14.))
    if _key in {"biotite_interface", "interface_clustering"}:
        _fields.append(field("contact_distance", "Contact cutoff (Å)", 5., minimum=.1, maximum=20.))
    if _profile.get("cohort"):
        _fields.append(field("similarity_threshold", "Similarity threshold", .8 if _key == "sequence_clustering" else .5, minimum=.01, maximum=1.))
    if _key == "foldseek":
        _fields.append(field("coverage", "Alignment coverage", .8, minimum=.01, maximum=1.))
    if _key == "pharmit_pose_match":
        _fields.append(field("pharmacophore_query", "Pharmit query", "", kind="text", section="basic"))
        _fields.append(field("skip_without_query", "Skip if no reference query is selected", False, kind="boolean"))
    if _key in {"rosetta_fastrelax", "docked_pose_assess"}:
        _fields.extend([field("relax_repeats", "Relax repeats", 1, minimum=1, maximum=5, section="basic"),
                        field("pocket_radius", "Flexible side-chain radius (Å)",
                              6.0 if _key == "docked_pose_assess" else 0.0, minimum=0., maximum=12., section="basic")])
    if _key == "docked_pose_assess":
        _fields.extend([
            field("run_plip", "Run PLIP", True, kind="boolean"),
            field("run_pandamap", "Run PandaMap", True, kind="boolean"),
            field("pharmacophore_query", "Pharmit query", "", kind="text", section="basic"),
            field("contact_rule_method", "Evaluate contact rules with", "native_ligand_interactions", kind="select",
                  options=["native_ligand_interactions", "plip", "pandamap"]),
        ])
    if _key == "ligand_pose_assessment":
        _fields.extend((
            field("buried_polar_atoms", "Buried unsatisfied polar atoms", True, kind="boolean"),
            field("torsions", "Torsion preferences (RDKit)", False, kind="boolean",
                  help="Report per-bond penalties from RDKit's experimental torsion profiles and list unmeasured bonds."),
        ))
    _description = ("Run FastRelax, PoseBusters and the selected interaction analyses on each batch’s workstation. "
                    "Return ranking measurements and references to worker-local artifacts." if _key == "docked_pose_assess"
                    else _profile.get("description", "Analyze one collection as a batch; retain all candidates and their per-item outcomes."))
    NODE_CATALOG[_key] = _spec(_key, _profile["name"], "Analysis", _description,
        accepts=["prediction", "candidates"] if _key == "ligand_pose_assessment" else ["sequence", "prediction", "candidates"],
        output="prediction", workflow="analysis." + _key, fields=_fields, color="#9a7854")


NODE_CATALOG.update({
    "docked_pose_source": _spec("docked_pose_source", "Docking results and target", "Input",
        "Filter a connected screening run or select saved docking runs. Use the receptor recorded by the docking engine.",
        output="candidates", fields=[
            field("pose_input", "Resume from", screening_stages.SCORES, kind="select", options=screening_stages.MODES),
            field("source_job", "Completed pipeline", "", kind="text"),
            field("source_step", "Saved output", "", kind="text"),
            field("docking_sources", "Docking runs and their score cutoffs", [], kind="json", section="basic"),
            field("connected_score_field", "Connected screen score", "vina_score", kind="text", section="basic"),
            field("connected_score_direction", "Connected screen ranking", "lower", kind="select", options=["lower","higher"], section="basic"),
            {**field("connected_score_threshold", "Connected screen cutoff", None, section="basic"), "nullable": True},
            field("target_source_structure_id", "Target from Datasets", "", kind="text", section="basic"),
            field("target_contacts", "Contacts in author numbering", [], kind="json"),
            field("contact_reference_job_id", "Reference interaction result", "", kind="text"),
            field("run_plip", "Also run PLIP", True, kind="boolean"),
            field("run_pandamap", "Also run PandaMap", True, kind="boolean"),
            field("pose_limit_per_run", "Maximum poses per input run", 250, minimum=0, maximum=100000),
        ]),
    "docked_pose_rank": _spec("docked_pose_rank", "Rank MD shortlist", "Collection",
        "Join results by exact pose. Require valid geometry and configured target contacts, then rank by reference features and Rosetta interface score.",
        accepts=["prediction", "candidates"], output="candidates", fields=[
            field("shortlist_limit", "Maximum shortlisted poses", 12, minimum=1, maximum=1000, section="basic"),
            field("contact_rule_method", "Evaluate contact rules with", "native_ligand_interactions", kind="select",
                  options=["native_ligand_interactions", "plip", "pandamap"], section="basic",
                  help="Enable the selected method and use its contacts for filtering. Other enabled methods keep separate evidence."),
        ]),
})
NODE_CATALOG["docked_pose_rank"]["inputs"][0]["multiple"] = True


# These are the same public workflow parameters used by the standalone input
# pages. Graph adapters supply structures, candidate collections and execution
# mode from connections; the form exposes the remaining engine controls.
_OPTIONAL_FIELDS = {
    "rfd3": [field("diffusion_batch_size", "Diffusion batch size", 1, minimum=1, maximum=32, section="basic"),
        field("step_scale", "Step scale", 1.5, minimum=1., maximum=5.),
        field("gamma_0", "Gamma 0", .6, minimum=0., maximum=1.),
        field("is_non_loopy", "Condition on non-loopy structures", True, kind="boolean"),
        field("classifier_free_guidance", "Classifier-free guidance", False, kind="boolean"),
        field("cfg_scale", "Guidance scale", 1.5, minimum=0., maximum=10.),
        field("low_memory_mode", "Low memory mode (experimental)", False, kind="boolean", help="The pinned Foundry checkpoint omits some chunked-only weights; this mode may reduce prediction quality.")],
    "rfdiffusion": [field("model_weights", "Model weights", "Complex_base", kind="text"),
        field("rfdiffusion_guidance_preset", "Guidance preset", "none", kind="text"),
        field("deterministic", "Deterministic sampling", False, kind="boolean"),
        field("save_trajectory", "Save diffusion trajectory", False, kind="boolean")],
    "genie3": [field("direction_scale", "Direction scale", 0., minimum=0.),
        field("compile_generation", "Compile generation model", False, kind="boolean")],
    "pxdesign": [field("dtype", "Precision", "bf16", kind="select", options=["bf16", "fp32"]),
        field("use_fast_ln", "Fast layer normalization", True, kind="boolean"),
        field("use_deepspeed_evo_attention", "DeepSpeed Evo attention", False, kind="boolean"),
        field("prepare_target_msa", "Prepare target MSA", True, kind="boolean")],
    "bindcraft2": [field("modality", "Binder format", "binder", kind="select",
        options=["binder", "large_binder", "peptide", "cyclic_peptide", "VHH", "scFv", "Fab", "ARP", "multidomain", "homo_oligomer"], section="basic"),
        field("scaffold_edits", "Scaffold edit regions", "", kind="text", section="basic",
              help="Leave blank to use the native VHH, scFv, Fab or ARP preset."),
        field("campaign_seed", "Campaign seed (0 = random)", 0, minimum=0, maximum=2147483647),
        field("max_trajectories", "Maximum native trajectory attempts (0 = design count)", 0, minimum=0, maximum=100000,
              help="Independent native stopping cap. Zero preserves the saved graph's design-count cap."),
        field("workers_per_gpu", "Native workers per GPU", "auto", kind="select", options=["auto", "1", "2", "3", "4"],
              help="Native workers inside the whole invocation; separate from scheduler concurrency."),
        field("engine_overrides_json", "Advanced native BindCraft2 settings (JSON object)", "{}", kind="text",
              help="Existing native settings, including design stages and evaluation models. Trajectory limits and workflow mode remain controlled by the tile."),
        field("redesign_interface", "Redesign interface", False, kind="boolean"),
        field("coldspots", "Coldspot override", "", kind="text", help="Leave empty to inherit coldspots from the connected Target block.")],
    "boltzgen": [field("task", "Binder design protocol", "protein", kind="select",
        options=["protein", "peptide", "cyclotide", "nanobody"], section="basic"),
        field("peptide_sequence", "Linear peptide length or sequence specification", "12..20", kind="text", section="basic"),
        field("cyclotide_sequence", "Cyclotide sequence specification", "3C8C6C5C3C1C2", kind="text", section="basic"),
        field("scaffold_name", "Nanobody scaffold", "7eow", kind="text", section="basic"),
        field("sampling_steps", "Sampling steps", 20, minimum=1, maximum=2000),
        field("omit_amino_acids", "Excluded amino acids", "", kind="text"),
        field("non_binding_residues", "Non-binding residues override", "", kind="text", help="Leave empty to inherit coldspots from the connected Target block. BoltzGen maps these residues to its chain-local numbering."),
        field("filter_binding_site_adherence", "Filter binding-site adherence", False, kind="boolean")],
    "protpardelle": [field("step_scale", "Step scale", 1.2, minimum=0.),
        field("schurn", "Sampling churn", 200, minimum=0),
        field("crop_cond_start", "Crop conditioning start", 0., minimum=0., maximum=1.),
        field("batch_size", "Batch size", 1, minimum=1, maximum=128), SEED],
    "complexa": [field("n_steps", "Sampling steps", 400, minimum=50, maximum=1000),
        field("search_strategy", "Search strategy", "auto", kind="select", options=["auto", "best-of-n", "single-pass"]),
        field("guidance_weight", "Guidance weight", 1., minimum=0., maximum=1.),
        field("sampling_noise", "Sampling noise", .1, minimum=0., maximum=1.),
        field("deduplicate_sequences", "Remove duplicate sequences", True, kind="boolean"),
        field("replicas", "Replicas", 2, minimum=1, maximum=128),
        field("batch_size", "Batch size", 1, minimum=1, maximum=128)],
    "esm_binder": [field("learning_rate", "Learning rate", .1, minimum=.00001, maximum=10.),
        field("compile_model", "Compile model", False, kind="boolean"),
        field("checkpoint_lm", "Checkpoint language model", False, kind="boolean")],
    "foundry_mpnn": [field("number_of_batches", "Number of batches", 1, minimum=1, maximum=1000)],
    "ligandmpnn": [field("omit_aas", "Excluded amino acids", "CX", kind="text"),
        field("require_backbone_hotspot_filter_pass", "Require backbone hotspot filter pass", False, kind="boolean")],
    "rf3": [field("n_recycles", "Recycles", 10, minimum=1, maximum=100),
        field("num_steps", "Diffusion steps", 50, minimum=1, maximum=2000),
        field("diffusion_batch_size", "Number of samples", 5, minimum=1, maximum=100, section="basic"), SEED],
    "boltz2": [field("generate_ipsae", "Calculate ipSAE", True, kind="boolean")],
    "af2": [SEED, field("af2_validation_mode", "AF2 validation mode", "auto", kind="select", section="basic",
        options=["auto", "conditioned_self_consistency", "target_only"], help="Conditioned: initialize with the designed complex. Target-only: retain target template/sequence/side chains and supply binder sequence without binder coordinates. Neither mode measures experimental binding probability."),
        field("model_count", "Number of models", 1, minimum=1, maximum=5, section="basic"),
        field("multimer", "Use multimer model", True, kind="boolean"),
        field("use_binder_template", "Use binder template", False, kind="boolean"),
        field("use_interface_template", "Use whole-complex template", False, kind="boolean"),
        field("msa_source", "MSA source", "auto", kind="select", options=["auto", "single_sequence", "reference_then_colabfold"]),
        field("msa_max_depth", "Maximum MSA depth", 1024, minimum=1, maximum=10000)],
    "esmfold": [field("min_plddt", "Minimum pLDDT", 70., minimum=0., maximum=100.),
        field("num_recycles", "Recycles", 4, minimum=1, maximum=100)],
}
_OPTIONAL_FIELDS["genie3_pipeline"] = _OPTIONAL_FIELDS["genie3"] + [
    field("inverse_folding_num_seq", "Sequences per backbone", 1, minimum=1, maximum=1000),
    field("folding_num_models", "Folding models", 5, minimum=1, maximum=5),
    field("folding_num_recycles", "Folding recycles", 20, minimum=1, maximum=100)]
_OPTIONAL_FIELDS["pxdesign_pipeline"] = copy.deepcopy(_OPTIONAL_FIELDS["pxdesign"])
_OPTIONAL_FIELDS["complexa_generator"] = [copy.deepcopy(f) for f in _OPTIONAL_FIELDS["complexa"] if f["name"] not in {"search_strategy","replicas"}]
_OPTIONAL_FIELDS["pxdesign"] = [f for f in _OPTIONAL_FIELDS["pxdesign"] if f["name"] != "prepare_target_msa"]
for _kind, _fields in _OPTIONAL_FIELDS.items():
    NODE_CATALOG[_kind]["fields"].extend(copy.deepcopy(_fields))
NODE_CATALOG["turbocraft2"] = {
    **copy.deepcopy(NODE_CATALOG["bindcraft2"]),
    "key": "turbocraft2",
    "label": "TurboCraft2",
    "description": "Run CUDA-accelerated design, ProteinMPNN redesign, validation and filtering.",
    "workflow": "design.turbocraft2",
}
for _kind in ("bindcraft2", "bindcraft2_generator", "turbocraft2"):
    _fields = copy.deepcopy(NODE_CATALOG[_kind]["fields"])
    NODE_CATALOG[_kind]["fields"] = _fields
    if _kind == "bindcraft2_generator":
        _fields.extend(copy.deepcopy(item) for item in _OPTIONAL_FIELDS["bindcraft2"]
                       if item["name"] in {"campaign_seed", "workers_per_gpu", "engine_overrides_json", "coldspots"})
    for _field in _fields:
        if _field["name"] == "binder_length":
            _field["default"] = "60-180"
        if _kind != "bindcraft2_generator" and _field["name"] == "num_designs":
            _field["default"] = 1
        if _field["name"] == "max_trajectories":
            _field["default"] = 10
    _fields.extend([
        field("conformational_objective", "Conformational objective", "none", kind="select",
              options=["none", "induced_fit", "fold_switch"]),
        field("design_properties", "Design properties", [], kind="json"),
        field("excluded_amino_acids", "Excluded amino acids", [], kind="json"),
        field("amino_acid_bias", "Amino acid bias", {}, kind="object"),
        field("binder_copies", "Binder copies", 2, minimum=1, maximum=24),
        field("number_of_domains", "Number of domains", 2, minimum=2, maximum=12),
        field("second_target", "Second target", {}, kind="object"),
        field("cpu_cores", "CPU cores", 4, minimum=1, maximum=256),
    ])
    if _kind != "bindcraft2_generator":
        _fields.append(field("quality_filters", "Candidate quality filters", {}, kind="object"))

_BOLTZGEN_PROTOCOLS = ["protein-anything", "peptide-anything", "protein-small_molecule", "nanobody-anything"]
for _kind in ("boltzgen", "boltzgen_generator"):
    _fields = copy.deepcopy(NODE_CATALOG[_kind]["fields"])
    NODE_CATALOG[_kind]["fields"] = _fields
    for _field in _fields:
        if _field["name"] == "binder_length":
            _field["default"] = "60-180"
        if _field["name"] == "num_designs":
            _field["max"] = 500_000
        if _field["name"] == "sampling_steps":
            _field.pop("max", None)
        if _field["name"] == "task":
            _field["options"] = ["protein", "nanobody", "peptide", "cyclotide", "yaml", "redesign"]
        if _field["name"] == "budget":
            _field.update(default=0, min=0)
    _fields.extend([
        {**field("diffusion_batch_size", "Diffusion batch size", None, minimum=1), "nullable": True, "integer": True},
        field("design_yaml", "Design specification", "", kind="text"),
        field("yaml_protocol", "Protocol", "protein-anything", kind="select", options=_BOLTZGEN_PROTOCOLS),
    ])
    if _kind == "boltzgen":
        _fields.append(field("additional_filters", "Additional filters", [], kind="json"))
    else:
        _fields.extend(copy.deepcopy(item) for item in _OPTIONAL_FIELDS["boltzgen"]
                       if item["name"] in {"scaffold_name", "peptide_sequence", "cyclotide_sequence"})
NODE_CATALOG["complexa"]["fields"].extend(copy.deepcopy(field) for field in NODE_CATALOG["complexa_generator"]["fields"]
                                        if field["name"] in {"pipeline_task", "ligand", "motif_atom_spec"})
for _kind in ("complexa", "complexa_generator"):
    NODE_CATALOG[_kind]["fields"] = copy.deepcopy(NODE_CATALOG[_kind]["fields"])
    for _field in NODE_CATALOG[_kind]["fields"]:
        if _field["name"] == "binder_length":
            _field["default"] = "70-150"
        if _field["name"] == "num_designs":
            _field["default"] = 4
        if _field["name"] == "search_strategy":
            _field["default"] = "best-of-n"
NODE_CATALOG["rfd3"]["fields"] = copy.deepcopy(NODE_CATALOG["rfd3"]["fields"])
for _field in NODE_CATALOG["rfd3"]["fields"]:
    if _field["name"] == "binder_length":
        _field["default"] = "100-150"
    if _field["name"] == "num_designs":
        _field["default"] = 8
    if _field["name"] == "timesteps":
        _field["default"] = 200
NODE_CATALOG["rfd3"]["fields"].extend([
    field("cpu_cores", "CPU cores", 4, minimum=1, maximum=256),
    field("ori_token", "Design center", [], kind="json"),
    field("ligands", "Ligands to retain", [], kind="json"),
    field("atom_conditions", "Ligand atom conditions", [], kind="json"),
])
for _field in NODE_CATALOG["turbocraft2"]["fields"]:
    if _field["name"] == "engine_overrides_json":
        _field["label"] = "Advanced native TurboCraft2 settings (JSON object)"
# Primary controls have the same simple form structure as the tool pages.
for _specification in NODE_CATALOG.values():
    for _field in _specification["fields"]:
        if _field["name"] in {"num_designs", "binder_length", "sequences", "model_type", "optimization_steps"}:
            _field["section"] = "basic"

# One tool contract and form for both saved MPNN kinds. Keep the old kind IDs
# so saved Foundry graphs remain editable without rewriting their history.
from mn_molecular_design_studio import mpnn_input
_mpnn_fields = [field("sequences", "Number of Sequences", 2, minimum=1, maximum=10000, section="basic")]
for _name, _default in mpnn_input.defaults().items():
    if _name == "num_seq_per_target":
        continue
    if _name == "model_type":
        _mpnn_fields.append(field(_name, "Model Type", _default, kind="select", options=list(mpnn_input.MODELS), section="basic"))
    elif _name == "sequence_stage":
        _mpnn_fields.append(field(_name, "Sequence-design stage", _default, kind="select",
            options=["redesign", "initial", "soluble_optimization"], section="basic",
            help="Initial: ProteinMPNN for backbone-only candidates, preserve co-designed sequences. Soluble optimization: optional interface-fixed redesign, retaining parents. Trained on soluble proteins; no experimental solubility guarantee."))
    elif _name == "backend":
        _mpnn_fields.append(field(_name, "Execution backend", _default, kind="select", options=["auto", "shared_ligandmpnn", "foundry"]))
    else:
        _default = 0 if _name == "seed" else "" if _default is None or isinstance(_default, dict) else _default
        _mpnn_fields.append(field(
            _name,
            "Fix interface residues from valid generator sequences" if _name == "fix_interface_residues" else _name.replace("_", " ").capitalize(),
            _default,
            kind="boolean" if isinstance(_default, bool) else "number" if isinstance(_default, (float, int)) else "text",
            help="Fix binder residues with a target heavy-atom contact at the interface cutoff (Å). Requires explicit chain roles and matching sequence/structure; ambiguous mappings are rejected." if _name == "fix_interface_residues" else None,
        ))
for _kind in ("ligandmpnn", "foundry_mpnn"):
    _specification = NODE_CATALOG[_kind]
    _specification.update(label="ProteinMPNN", workflow="sequence.mpnn", formats=["pdb", "cif"], fields=copy.deepcopy(_mpnn_fields))
    _specification["inputs"][0]["accepts"] = ["target", "backbone", "sequence", "prediction"]
    _specification["inputs"][0]["multiple"] = True
NODE_CATALOG["foundry_mpnn"]["hidden"] = True
NODE_CATALOG["foundry_mpnn"]["fields"].append(field("number_of_batches", "Number of batches", 1, minimum=1, maximum=1000))
for _kind in ("sabr", "abmpnn"):
    NODE_CATALOG[_kind]["inputs"][0]["multiple"] = True
NODE_CATALOG["abmpnn"]["inputs"][0]["accepts"].append("target")
NODE_CATALOG["abmpnn"]["fields"].append(field("design_chains", "Designed chains", "", kind="text"))
for _kind in ("ligandmpnn", "foundry_mpnn", "abmpnn"):
    NODE_CATALOG[_kind]["inputs"][0]["label"] = "Structure or candidates"
    NODE_CATALOG[_kind]["target_context_support"] = "structure_only"


# Existing pipeline kinds retain their original workflow contract for saved
# versions. The four tool tiles and generator kinds have dedicated contracts.
from mn_molecular_design_studio import generator_input
NODE_CATALOG['protpardelle_pipeline']=copy.deepcopy(NODE_CATALOG['protpardelle'])
NODE_CATALOG['protpardelle_pipeline'].update(key='protpardelle_pipeline',label='Protpardelle-1C native pipeline')
for _legacy in ('protpardelle_pipeline','genie3_pipeline','pxdesign_pipeline'):
    NODE_CATALOG[_legacy]['hidden']=True
for _engine,_metadata in generator_input.ENGINES.items():
    NODE_CATALOG[_engine]=_spec(_engine,_metadata['title'],'Design engine',_metadata['description']+' Generation only.',
        accepts=['target'],output='backbone',workflow=generator_input.WORKFLOWS[_engine],
        fields=generator_input.canvas_fields(_engine),formats=('cif',) if _engine=='pxdesign' else ('pdb',))
    NODE_CATALOG[_engine]['inputs'][0]['optional']=True
    NODE_CATALOG[_engine]['inputs'][0]['label']='Target (optional)'
NODE_CATALOG["rfdiffusion_beta_pairing"] = _spec(
    "rfdiffusion_beta_pairing",
    "RFdiffusion β-pairing",
    "Design engine",
    "Generate binder backbones with explicit target–binder β-strand SS/adjacency interface conditioning. Connect ProteinMPNN and AlphaFold2 Initial Guess after this step.",
    accepts=["target"],
    output="backbone",
    workflow="design.rfdiffusion_beta_pairing",
    formats=("pdb",),
    fields=[
        field("target_pdb", "Target PDB (optional when connected)", "", kind="text", section="basic"),
        field("target_chain", "Target chain (blank = connected chain)", "", kind="text", section="basic"),
        field("target_beta_strands", "Target β-strand residues", "", kind="text", section="basic", help="Use ranges such as B99-103,B120-124. Each continuous segment gets a corresponding designed binder β-strand."),
        field("binder_length", "Binder length", 65, minimum=30, maximum=500, section="basic"),
        field("binder_strand_length", "Designed β-strand length", 6, minimum=3, maximum=40, section="basic"),
        field("num_designs", "Number of backbones", 10, minimum=1, maximum=10000, section="basic"),
        field("timesteps", "Diffusion timesteps", 50, minimum=1, maximum=200),
        field("systematic_sampling", "Systematic register sampling", False, kind="boolean"),
        field("cpu_cores", "CPU cores for tensor generation", 4, minimum=1, maximum=256),
        SEED,
    ],
    color="#27674e",
)
NODE_CATALOG["rfdiffusion_beta_pairing"]["inputs"][0]["optional"] = True
NODE_CATALOG["rfdiffusion_beta_pairing"]["inputs"][0]["label"] = "Target (optional)"
for _kind in TEMPLATE_IDR_STEPS:
    NODE_CATALOG[_kind]["inputs"][0].update(optional=True, label="IDR sequence (optional)")
NODE_CATALOG["rfd4"]["inputs"][0].update(optional=True, label="Target (when required by task)")
for _kind, _label, _category, _description, _excluded_tasks in (
    ("rfd4_full", "RFD4-Proteina", "Design pipeline",
     "Generate designs with optional native refolding. Use the connected structure as the target.",
     {"cyclic_peptide_binder", "rna_design", "score_structures"}),
    ("rfd4_engine", "RFD4-Proteina Engine", "Design engine",
     "Generate designs. Connect a compatible prediction node for independent refolding.", {"score_structures"}),
):
    NODE_CATALOG[_kind] = {**copy.deepcopy(NODE_CATALOG["rfd4"]), "key": _kind,
                           "label": _label, "category": _category, "description": _description}
    for _field in NODE_CATALOG[_kind]["fields"]:
        if _field["name"] == "task":
            _field["options"] = [task for task in _field["options"] if task not in _excluded_tasks]
        if _field["name"] == "options_json":
            _field["help"] = "Advanced RFD4 task and native evaluation settings."
for _kind, _label, _workflow, _description in (
    ("rfd4_cuda", CUDA_LABEL, CUDA_WORKFLOW, "Generate with the CUDA engine and retain OpenFold3 PAE with each refolded structure."),
    ("rfd4_engine_cuda", GENERATION_ONLY_LABEL, GENERATION_ONLY_WORKFLOW, "Run the CUDA design engine. Connect a prediction node for independent refolding."),
):
    NODE_CATALOG[_kind] = {**copy.deepcopy(NODE_CATALOG["rfd4"]), "key": _kind,
                           "label": _label, "workflow": _workflow, "description": _description}
    for _field in NODE_CATALOG[_kind]["fields"]:
        if _field["name"] == "task":
            _field["options"] = [task for task in _field["options"] if task not in CUDA_TASKS_EXCLUDED]
        if _field["name"] == "options_json":
            _field["help"] = "Advanced settings for CUDA generation."
for _kind in RFD4_ORIGINAL_DESIGN_NODES:
    NODE_CATALOG[_kind]["fields"].extend([
        field("batch_size", "RFD4 GPU Batch Size", MODEL_COMPUTE_DEFAULTS["batch_size"], minimum=1, maximum=MAX_MODEL_BATCH_SIZE),
        field("compile_model", "Compile Model", MODEL_COMPUTE_DEFAULTS["compile_model"], kind="boolean"),
        field("avoid_structures", "Structures to Avoid", [], kind="json"),
        field("also_bind_structures", "Structures to Also Bind", [], kind="json"),
    ])
NODE_CATALOG["rfd4"]["hidden"] = True
NODE_CATALOG["rfd4_fold_cuda"] = {
    **copy.deepcopy(NODE_CATALOG["rfd4_fold"]), "key": "rfd4_fold_cuda", "label": CUDA_FOLDING_LABEL,
    "workflow": CUDA_FOLDING_WORKFLOW,
    "description": "Fold supplied protein sequences or connected generated structures with the CUDA RFD4 model.",
}
NODE_CATALOG["rfd4_fold"]["fields"].extend([
    field("batch_size", "RFD4 GPU Batch Size", MODEL_COMPUTE_DEFAULTS["batch_size"], minimum=1, maximum=MAX_MODEL_BATCH_SIZE),
    field("compile_model", "Compile Model", MODEL_COMPUTE_DEFAULTS["compile_model"], kind="boolean"),
])
# Only BindCraft2 and BoltzGen expose
# matching engine inputs. The canvas shows this support state on every generator.
for _kind in ('rfd3','rfdiffusion','genie3','pxdesign','pxdesign_pipeline','genie3_pipeline',
              'protpardelle','protpardelle_pipeline','complexa','complexa_generator','esm_binder'):
    NODE_CATALOG[_kind]['coldspot_support'] = 'unsupported'
for _kind in ('bindcraft2','bindcraft2_generator','turbocraft2'):
    NODE_CATALOG[_kind]['coldspot_support'] = 'native'
for _kind in ('boltzgen','boltzgen_generator'):
    NODE_CATALOG[_kind]['coldspot_support'] = 'mapped'
for _kind in ('rfd3', 'rfdiffusion', 'genie3', 'pxdesign', 'pxdesign_pipeline',
              'genie3_pipeline', 'protpardelle', 'bindcraft2', 'bindcraft2_generator', 'turbocraft2', 'boltzgen',
              'boltzgen_generator', 'complexa'):
    NODE_CATALOG[_kind]['hotspot_support'] = 'native'
NODE_CATALOG['complexa_generator']['hotspot_support'] = 'conditional'
NODE_CATALOG['protpardelle_pipeline']['hotspot_support'] = 'unsupported'
NODE_CATALOG['esm_binder']['hotspot_support'] = 'local'
NODE_CATALOG['esm_binder']['fields'].append(field("hotspots", "Target hotspot residues", "", kind="text"))
NODE_CATALOG['surface_analysis']['hotspot_support'] = 'unsupported'
NODE_CATALOG['surface_analysis']['coldspot_support'] = 'unsupported'
NODE_CATALOG['surface_analysis']['target_context_support'] = 'structure_only'


def _uses_binder_context(kind: str) -> bool:
    """Whether a node can use at least one shared binder-site annotation."""
    spec = NODE_CATALOG.get(kind, {})
    return (
        spec.get('hotspot_support') in {'native', 'conditional'}
        or spec.get('coldspot_support') in {'native', 'mapped'}
    )


NODE_CATALOG["binder_context"]["hidden"] = True


NODE_CATALOG['backbone_source']=_spec('backbone_source','Generated project backbones','Input',
    'Choose completed PXDesign, RFdiffusion, Genie3 or Protpardelle generation outputs in this project.',output='backbone',
    color='#758f84',fields=[field('source_run_dir','Generator run','',kind='text')])
NODE_CATALOG['protenix']=_spec('protenix','Protenix','Structure prediction','Evaluate designed complexes using the shared target MSA preparation.',
    accepts=['sequence','prediction'],output='prediction',workflow='refolding.protenix',color='#477e9b',formats=('cif',),fields=[
        field('use_msa','Use cached target MSA; fetch if missing',True,kind='boolean'),
        field('cycle','Recycles',10,minimum=1,maximum=100),field('diffusion_steps','Diffusion steps',200,minimum=1,maximum=2000),
        field('samples','Number of samples',1,minimum=1,maximum=100,section='basic')])
NODE_CATALOG['openfold3_legacy']=_spec(
    'openfold3_legacy','OpenFold3 · P2 weights','Structure prediction',
    'Run the standalone OpenFold3 0.5 P2 workflow on connected candidate complexes.',
    accepts=['sequence','prediction'],output='prediction',workflow='refolding.openfold3',color='#477e9b',formats=('cif',),fields=[
        field('use_target_msa','Use cached target MSA; fetch if missing',True,kind='boolean',section='basic'),
        field('num_diffusion_samples','Diffusion samples',5,minimum=1,maximum=100,section='basic'),
        field('num_model_seeds','Model seeds',1,minimum=1,maximum=10),
        field('num_recycles','Recycles',3,minimum=1,maximum=100),
        field('use_msa_server','Allow MSA server fallback',False,kind='boolean')])
NODE_CATALOG['protenix_cli']=_spec(
    'protenix_cli','Protenix 2.0 · CLI','Structure prediction',
    'Run the standalone Protenix 2.0 CLI workflow on connected candidate complexes.',
    accepts=['sequence','prediction'],output='prediction',workflow='refolding.protenix_cli',color='#477e9b',formats=('cif',),fields=[
        field('use_msa','Use cached target MSA; fetch if missing',True,kind='boolean',section='basic'),
        field('use_template','Use templates',False,kind='boolean',section='basic'),
        field('cycle','Recycles',10,minimum=1,maximum=100),
        field('diffusion_steps','Diffusion steps',200,minimum=1,maximum=1000),
        field('samples','Samples per candidate',1,minimum=1,maximum=100,section='basic'),
        field('seeds','Random seeds', '101',kind='text')])
# Keep the legacy/direct Protenix adapters on the canvas for saved graphs and
# explicit use, while the comparative co-folder picker presents the two
# versioned optimized profiles as the canonical Protenix choices.
for _kind in ('protenix', 'protenix_cli'):
    NODE_CATALOG[_kind]['cofolder_selector_visible'] = False
NODE_CATALOG['boltzgen_fold_batch']=_spec(
    'boltzgen_fold_batch','BoltzGen Fold · candidate refolding','Structure prediction',
    'Run the standalone BoltzGen target-template folding workflow on connected candidate complexes.',
    accepts=['sequence','prediction'],output='prediction',workflow='refolding.boltzgen_fold',color='#477e9b',formats=('cif',),fields=[
        field('recycling_steps','Recycling steps',3,minimum=1,maximum=100),
        field('sampling_steps','Sampling steps',200,minimum=1,maximum=1000),
        field('diffusion_samples','Diffusion samples',5,minimum=1,maximum=100,section='basic')])
for _kind in ('openfold3_legacy','protenix_cli','boltzgen_fold_batch'):
    NODE_CATALOG[_kind]['replacement_group']='complex_prediction'

# Expose the cofolding engines already available as standalone tiles in the
# canvas replacement menu. Existing hand-adapted nodes keep their saved kind
# IDs; the remaining optimized profiles use the shared prediction workflow.
from mn_molecular_design_studio.engine.workflow_engine.workflows import optimized_prediction as _optimized_prediction

OPTIMIZED_PREDICTION_NODE_ENGINES: dict[str, str] = {}
_existing_profile_nodes = {
    'alphafold3',  # the AF3 node below carries its terms checkbox explicitly
    'boltz2',      # the existing node keeps its familiar Boltz-2 input mask
    'rf3_foundry', # the existing RF3 node keeps its Foundry options
}


def _prediction_profile_fields(engine: str, profile: dict[str, Any]) -> list[dict[str, Any]]:
    from mn_molecular_design_studio.prediction_configuration import prediction_sample_defaults

    if engine == "localfold":
        from mn_molecular_design_studio.localfold import profile_for
        profile = profile_for(profile, "alphafold3")
    samples, maximum = prediction_sample_defaults(profile)
    fields = []
    if not profile.get('native_cuda_model'):
        fields.append(field('optimization_mode', 'Optimization mode', 'off', kind='select',
                            options=list(profile['modes']), section='basic'))
    fields.extend([
        field('samples', 'Samples per candidate', samples, minimum=1, maximum=maximum, section='basic'),
        field('cpu_cores', 'CPU cores', 4, minimum=1, maximum=256),
        field('num_recycles', 'Recycles', int(profile.get('default_recycles', 10)),
              minimum=0 if engine == "localfold" else 1, maximum=100),
        field('seed', 'Random seed (0 = random)', 0, minimum=0, maximum=2147483647),
    ])
    if profile.get('supports_msa') and any(item['key'] == 'use_msa' for item in profile.get('settings', ())):
        msa_default = next(bool(item.get('default', True)) for item in profile.get('settings', ()) if item['key'] == 'use_msa')
        fields.append(field('target_use_msa', 'Use cached target MSA; fetch if missing', msa_default,
                            kind='boolean', section='basic',
                            help='Uses the target chain MSA. Newly designed binder chains stay single-sequence.'))
    if profile.get('supports_templates') and not profile.get('requires_target_template'):
        fields.append(TEMPLATE)
    if profile.get('requires_target_template'):
        fields.extend([
            field('target_pdb', 'Target PDB path', '', kind='text', section='basic',
                  help='BoltzGen Fold needs a PDB target structure; a target sequence alone is not sufficient.'),
            field('target_chain_id', 'Target PDB chain ID', 'A', kind='text', section='basic'),
        ])

    declared = {item["name"] for item in fields}
    for setting in profile.get('settings', ()):
        key = setting['key']
        if key in declared or key in {'use_msa', 'use_msa_server'}:
            continue
        kind = setting.get('type')
        if kind == 'bool':
            kind = 'boolean'
        elif kind == 'select':
            kind = 'select'
        elif kind == 'text':
            kind = 'text'
        else:
            kind = 'number'
        choices = setting.get('choices', ())
        options = [choice[0] if isinstance(choice, (tuple, list)) else choice for choice in choices]
        entry = field(
            key, setting.get('label', key.replace('_', ' ').capitalize()), setting.get('default'),
            kind=kind, minimum=setting.get('min'), maximum=setting.get('max'),
            options=options, help=setting.get('help'),
        )
        if setting.get('multiline'):
            entry['multiline'] = True
        fields.append(entry)
    if profile.get('terms'):
        fields.append(field('accept_alphafold3_terms', 'Accept official AlphaFold3 weight terms', False,
                            kind='boolean', help='Required when using the official AlphaFold 3 weights.'))
    return fields


def localfold_step_parameters(params):
    """Fill omitted model-dependent fields in partial drafts from the standalone profile."""
    from mn_molecular_design_studio.localfold import MODELS, profile_for

    model = params.get("model", "alphafold3")
    if not isinstance(model, str) or model not in MODELS:
        return params
    profile = profile_for(_optimized_prediction.ENGINE_PROFILES["localfold"], model)
    defaults = {"samples": profile["default_samples"], "num_recycles": profile["default_recycles"]}
    defaults.update({item["key"]: item["default"] for item in profile["settings"]
                     if item["key"] in {"msa_mode", "num_sampling_steps", "max_msa_seqs", "max_extra_msa_seqs"}})
    return {**defaults, **params}


def _prediction_task_support(engine: str, profile: dict[str, Any]) -> set[str]:
    """Return molecule tasks accepted by the shared prediction input adapter."""
    if engine == 'esmfold':
        # The shared ESMFold adapter accepts multichain FASTA; its profile text
        # flags complex use as exploratory because the model was trained on monomers.
        return {'protein', 'protein_protein'}
    if profile.get('input_kind') == 'boltzgen':
        return {'protein_protein'}
    supported = {'protein', 'protein_protein'}
    molecule_inputs = set(profile.get('molecule_inputs', ()))
    if molecule_inputs.intersection({'ligand_ccd_codes', 'ligand_smiles'}):
        supported.add('protein_ligand')
    if 'dna_sequences' in molecule_inputs:
        supported.add('protein_dna')
    if 'rna_sequences' in molecule_inputs:
        supported.add('protein_rna')
    if profile.get('supports_cyclic'):
        supported.add('protein_macrocyclic')
    return supported


for _engine, _profile in _optimized_prediction.ENGINE_PROFILES.items():
    if _engine in _existing_profile_nodes:
        continue
    _kind = f'prediction_{_engine}'
    _description = (
        f"Predict structures for connected sequences or molecular inputs with {_profile['label']}."
        if _profile.get('native_cuda_model') else f"Refold connected target–binder candidates with {_profile['label']}."
    )
    if _profile.get('input_summary'):
        _description += f" {_profile['input_summary']}"
    if _profile.get('fixed_settings'):
        _description += " Fixed settings: " + "; ".join(_profile['fixed_settings']) + "."
    NODE_CATALOG[_kind] = _spec(
        _kind, _profile['label'], 'Structure prediction', _description,
        accepts=['sequence', 'prediction', 'molecule_task'], output='prediction',
        workflow='refolding.optimized_prediction', fields=_prediction_profile_fields(_engine, _profile),
        color='#477e9b', formats=('cif',) if _profile.get('native_cuda_model') else ('pdb', 'cif'),
    )
    NODE_CATALOG[_kind]['replacement_group'] = 'complex_prediction'
    NODE_CATALOG[_kind]['molecule_tasks'] = sorted(_prediction_task_support(_engine, _profile))
    _ligand_inputs = set(_profile.get('molecule_inputs', ()))
    NODE_CATALOG[_kind]['ligand_input_formats'] = sorted(
        ({'ccd'} if 'ligand_ccd_codes' in _ligand_inputs else set())
        | ({'smiles'} if 'ligand_smiles' in _ligand_inputs else set())
    )
    NODE_CATALOG[_kind]['requires_target_structure'] = bool(_profile.get('requires_target_template'))
    NODE_CATALOG[_kind]['engine_profile'] = _engine
    OPTIMIZED_PREDICTION_NODE_ENGINES[_kind] = _engine

# One saved RF3 node serves two input modes. Keep the saved candidate
# field names and project the molecular tile's bounds onto those same keys.
RF3_MOLECULE_NAMES = {"samples": "diffusion_batch_size", "num_recycles": "n_recycles",
                      "target_use_msa": "use_target_msa"}
RF3_MOLECULE_FIELDS = [
    dict(item, name=RF3_MOLECULE_NAMES.get(item["name"], item["name"]))
    for item in _prediction_profile_fields("rf3_foundry", _optimized_prediction.ENGINE_PROFILES["rf3_foundry"])
]
RF3_MOLECULE_ONLY = frozenset(
    item["name"] for item in RF3_MOLECULE_FIELDS
    if item["name"] not in {f["name"] for f in NODE_CATALOG["rf3"]["fields"]}
)
NODE_CATALOG["rf3"]["fields"].extend(
    dict(item, molecular_input_only=True) for item in RF3_MOLECULE_FIELDS if item["name"] in RF3_MOLECULE_ONLY
)

for _kind in ("boltz2", "af3"):
    _profile = _optimized_prediction.ENGINE_PROFILES["alphafold3" if _kind == "af3" else _kind]
    _fields = NODE_CATALOG[_kind]["fields"]
    _profile_fields = _prediction_profile_fields(_kind, _profile)
    _existing_fields = {item["name"]: item for item in _fields}
    for _field in _profile_fields:
        _name = _field["name"]
        if _name not in _existing_fields:
            _fields.append(_field)
        elif _name in {"samples", "num_recycles"}:
            legacy = _existing_fields[_name]
            legacy["default"] = _field["default"]
            legacy["max"] = max(legacy["max"], _field["max"])

# Legacy candidate predictors use the matching registry controls and retain
# their existing stage and output contracts.
for _kind in ("protenix", "protenix_cli"):
    next(item for item in NODE_CATALOG[_kind]["fields"] if item["name"] == "samples")["default"] = 5
NODE_CATALOG["protenix_cli"]["fields"].extend([
    field("model_name", "Model name", "protenix_base_default_v1.0.0", kind="text"),
    field("dtype", "Precision", "bf16", kind="text"),
    field("use_default_params", "Use model defaults", True, kind="boolean"),
    field("batch_mode", "Enable native batch mode", True, kind="boolean"),
    field("batch_size", "Native batch size", 32, minimum=1),
])
NODE_CATALOG["prediction_af3_cuda"]["inputs"].append(
    {"id": "target", "label": "Target template", "accepts": ["target"], "optional": True},
)

for _kind in ('rf3', 'boltz2', 'af3', 'af2', 'protenix'):
    NODE_CATALOG[_kind]['replacement_group'] = 'complex_prediction'
NODE_CATALOG["esmfold"]["fields"].extend(
    item for item in _prediction_profile_fields("esmfold", _optimized_prediction.ENGINE_PROFILES["esmfold"])
    if item["name"] in {"cpu_cores", "max_tokens_per_batch", "chunk_size", "cpu_offload"}
)
NODE_CATALOG['esmfold']['replacement_group'] = 'monomer_prediction'
for _kind, _engine in {'rf3': 'rf3_foundry', 'boltz2': 'boltz2', 'af3': 'alphafold3'}.items():
    _profile = _optimized_prediction.ENGINE_PROFILES[_engine]
    NODE_CATALOG[_kind]['engine_profile'] = _engine
    NODE_CATALOG[_kind]['molecule_tasks'] = sorted(_prediction_task_support(_engine, _profile))
    _ligand_inputs = set(_profile.get('molecule_inputs', ()))
    NODE_CATALOG[_kind]['ligand_input_formats'] = sorted(
        ({'ccd'} if 'ligand_ccd_codes' in _ligand_inputs else set())
        | ({'smiles'} if 'ligand_smiles' in _ligand_inputs else set())
    )
NODE_CATALOG['af2']['molecule_tasks'] = ['protein_protein']
NODE_CATALOG['af2']['requires_target_structure'] = True

from mn_molecular_design_studio import inverse_folding_input
for _engine, _metadata in inverse_folding_input.ENGINES.items():
    NODE_CATALOG[_engine] = _spec(_engine, _metadata["title"], "Sequence design", _metadata["description"],
        accepts=["target", "backbone", "sequence", "prediction"], output="sequence", workflow=inverse_folding_input.WORKFLOWS[_engine],
        fields=inverse_folding_input.canvas_fields(_engine), color="#a88845")

# Generic collection sockets use the existing normalized-candidate transport.
NODE_CATALOG.update({
    "candidate_merge": _spec("candidate_merge", "Candidate collection", "Collection", "Combine candidate lists from several branches for the same target. The combined list records where each design came from.",
        accepts=["backbone", "sequence", "prediction", "candidates"], output="candidates", fields=[
            field("deduplication", "Sequence deduplication", "mark_duplicates", kind="select", options=["keep_all", "mark_duplicates"], section="basic"),
            field("data_handler", "Candidate data handler", "studio", kind="select", options=["studio", "chaperone"], section="advanced",
                  help="Optionally roundtrip merged rows through Chaperone's native PipelineDataHandler while preserving each full Studio candidate as the authoritative sidecar." ),
            field("chaperone_filter_expression", "Auxiliary Chaperone metric expression", "", kind="text", section="advanced",
                  help="Optional Chaperone FilterBlock expression. Its pass/fail status is recorded as auxiliary evidence; it does not change Studio acceptance or remove rows." )]),
    "shared_filter": _spec("shared_filter", "Shared scientific filters", "Collection", "Apply a binder acceptance profile to the output of Candidate collection. The profile can use binder format, target type, and existing measurements. Eligible designs can continue to the next prediction step.",
        accepts=["candidates", "sequence", "prediction"], output="sequence", fields=[
            field("binder_format", "Binder format", "auto", kind="select", options=["auto", "miniprotein", "large_protein", "peptide", "cyclic_peptide", "vhh", "scfv", "fab", "arp", "other"], section="basic",
                  help="Auto follows the connected generator task (RFD4 protein_binder → miniprotein; nanobody → VHH). Generic antibody tasks remain ambiguous and need an explicit format."),
        field("target_type", "Target type", "auto", kind="select", options=["auto", "structured", "fasta_idr"], section="basic",
              help="Auto follows the connected Target Structure and generator task. The resolved type is recorded in Results; ambiguous source inputs require an explicit choice."),
            field("policy_profile", "Acceptance profile", "auto", kind="select", options=["auto", "bindcraft2_reference", "custom"], section="basic",
                  help="Auto uses the BindCraft2 reference criteria selected from the connected design task, target type and evidence source. Entering custom rules makes Auto use those rules. Choose Custom to keep your own thresholds."),
            field("rules", "Scientific threshold rules", [], kind="json", section="basic"),
            field("informational_scores", "Informational measurements (no rejection gate)", [], kind="json", section="basic"),
            field("ranking_metric", "Optional acceptance ranking field", "", kind="text", section="basic"),
            field("exclude_native_rejected", "Exclude native-rejected designs from independent prediction", True, kind="boolean", section="basic")]),
    "candidate_analyzer": _spec("candidate_analyzer", "Unified candidate analyzer", "Collection", "Connect the candidate list and its prediction or analysis branches. Each design variant gets its own set of measurements, with missing results marked for review.",
        accepts=["candidates", "sequence", "prediction"], output="candidates", fields=[
            field("calculate_self_consistency", "Calculate target-aligned binder pose RMSD when a reference exists", False, kind="boolean", section="basic")]),
    "candidate_rank": _spec("candidate_rank", "Ranking and diversity", "Collection", "Rank eligible candidates using scores from comparable protocols. Set a shortlist size and optionally select one representative per exact sequence. All decisions are recorded.",
        accepts=["candidates"], output="candidates", fields=[
            field("rules", "Scientific threshold rules", [], kind="json", section="basic"),
            field("ranking_rules", "Ordered ranking measurements", [], kind="json", section="basic"),
            field("limit", "Selected candidates per comparable protocol (0 = unlimited)", 0, minimum=0, maximum=10000, section="basic"),
            field("unique_sequences", "Select one representative per exact sequence and protocol", True, kind="boolean", section="basic")]),
    "campaign_stop": _spec("campaign_stop", "Campaign Stop", "Campaign control",
        "Apply the existing distributed campaign controller to the compatible generator upstream of the Validation & Acceptance filter. Stop when the passing target, design-attempt cap, or configured time limit is reached.",
        accepts=["candidates", "sequence", "prediction"], output="sequence", color="#6b806e", fields=[
            field("passing_design_target", "Passing designs to collect", 100, minimum=1, maximum=1000000, section="basic"),
            field("max_design_attempts", "Maximum design attempts", 100000, minimum=1, maximum=10000000, section="basic",
                  help="Hard cap on requested design outputs, including rejected and unresolved designs."),
            field("designs_per_job", "Designs per native job", 1, minimum=1, maximum=10000, section="basic",
                  help="Native design count requested by each distributed job. This is distinct from the model's internal GPU microbatch size."),
            field("cpu_cores_per_job", "CPU cores per native job", 8, minimum=1, maximum=256, section="basic"),
            field("max_concurrent_generation_jobs", "Concurrent generation jobs", 4, minimum=1, maximum=128, section="basic"),
            field("max_concurrent_validations", "Concurrent validation jobs", 4, minimum=1, maximum=128, section="basic"),
            field("workstation_selection", "Workstation placement", "eligible", kind="select", options=["auto", "eligible", "local"], section="basic"),
            field("gpu_selection", "GPU selection per workstation", "all", kind="text", section="basic",
                  help="Use auto, eligible, all, or explicit device IDs such as 0 or 0,1."),
            field("unique_accepted", "Deduplicate passing sequences across workstations", False, kind="boolean", section="basic",
                  help="When enabled, sequence identities must be coordinated during the campaign and accepted-only artifact transfer is unavailable."),
            field("max_runtime_hours", "Maximum runtime in hours (0 = no time limit)", 0.0, minimum=0.0, maximum=87600.0, section="basic"),
            field("deadline_at", "Stop at absolute time (optional)", "", kind="text", section="basic",
                  help="ISO 8601 date/time with timezone, for example 2026-11-02T08:30:00+01:00. The earlier of runtime and deadline applies.")]),
})
for _kind in ("candidate_merge", "candidate_analyzer"):
    NODE_CATALOG[_kind]["inputs"][0]["multiple"] = True
NODE_CATALOG["filter"]["inputs"][0]["multiple"] = True
NODE_CATALOG["filter"]["outputs"] = [
    {"id": "out", "label": "Pass", "type": "candidates"},
    {"id": "fail", "label": "Fail", "type": "candidates"},
    {"id": "unresolved", "label": "Unresolved", "type": "candidates"},
]
for _kind, _specification in NODE_CATALOG.items():
    if _specification["category"] in {"Sequence design", "Structure prediction"}:
        for _socket in _specification["inputs"]:
            if "candidates" not in _socket["accepts"]:
                _socket["accepts"].append("candidates")
    if _specification['category'] == 'Sequence design' and not any(f['name'] == 'sequence_stage' for f in _specification['fields']):
        _specification['fields'].append(field('sequence_stage', 'Sequence-design stage', 'redesign', kind='select',
            options=['redesign', 'initial', 'soluble_optimization'], help='Initial designs backbone-only inputs and preserves existing native sequences. Soluble optimization is an optional conditional redesign stage.'))
    if _specification['category'] == 'Sequence design' and not any(f['name'] == 'optimization_enabled' for f in _specification['fields']):
        _specification['fields'].append(field('optimization_enabled', 'Enable optional redesign', False, kind='boolean'))

# Candidate-aware Analysis routes keep their existing prediction output while
# accepting a normalized collection. The graph runner maps their measured rows
# back to stable CandidateSet variants before Results or ranking.
for _kind in ('ipsae', 'rosetta_metrics'):
    if 'candidates' not in NODE_CATALOG[_kind]['inputs'][0]['accepts']:
        NODE_CATALOG[_kind]['inputs'][0]['accepts'].append('candidates')
NODE_CATALOG['ipsae']['inputs'][0]['multiple'] = True
NODE_CATALOG['ipsae']['inputs'][0]['label'] = 'Design / cofold candidates'
if 'prediction' not in NODE_CATALOG['candidate_rank']['inputs'][0]['accepts']:
    NODE_CATALOG['candidate_rank']['inputs'][0]['accepts'].append('prediction')

TEMPLATE_REFERENCES={
    'multi_generator_binder': ('https://www.anthropic.com/research/claude-scorpion-toxin-binder-design', 'General composition inspired by Figure 2: complete native generators, conditional initial ProteinMPNN, independent predictors and consolidated scientific evidence. No paper-specific target, campaign, thresholds or autonomous agent is reproduced.'),
    'peptide_trap': ('https://doi.org/10.1038/s41589-024-01578-5', 'Published peptide-trap scaffolds → burial-pattern matching and threading → Rosetta interface redesign → AlphaFold2 Initial Guess → Rosetta interface analysis. Uses the authors’ archived models and an adaptation of their deposited FastDesign/FastRelax protocol. C37 and the complete C104.1 model are available initially. Initial scaffold generation, hairpin retargeting and the paper’s complete selection procedure are not reproduced.'),
    'kejia_idr': ('https://github.com/drhicks/Kejia_peptide_binders', 'Kejia template threading and flexible peptide docking → ProteinMPNN → AlphaFold2 multimer with a whole-complex initial guess. This starter uses five sequences per backbone and five AF2 models. Native Kejia threading is reused; downstream Studio implementations replace the upstream cluster scripts. Iterative redesign, clustering and the modified diffusion refinement branch are not included automatically.'),
    'unidock_active_learning':('https://github.com/Novartis/OpenVS','Active-learning study template inspired by OpenVS: an independent centroid sample, configurable docking engine, cumulative score ranking, changing binder percentage, a 1024-bit/3000-node classifier, prediction across the compound library, and selection of predicted hits plus random exploration.'),
    'abmpnn_cdr_redesign':('https://app.tamarind.bio/tools/abmpnn','Select saved project designs, annotate antibody CDRs with SAbR, redesign selected loops with AbMPNN, then independently refold the redesigned sequences with Boltz-2 before sequence analysis and Results.'),
    'rfd4_protein_binder':('https://huggingface.co/spaces/nvidia/rfd4-proteina-zerogpu','RFD4-Proteina co-designs sequence and structure together. This starter sends the generated complex to Boltz-2, then calculates ipSAE and Rosetta interface metrics. Use a protein target structure; edit the RFD4 task options for exact condition controls.'),
    'rfd4_small_molecule':('https://github.com/RosettaCommons/RFD4-Proteina/blob/main/docs/examples/python_api_tutorial.ipynb','Small-molecule pocket design based on RFD4’s annotated-CIF Python tutorial. The RFD4 node accepts either guided ligand controls or an annotated CIF/native condition specification. The connected Boltz-2 step independently predicts the generated protein–ligand complex.'),
    'rfd4_enzyme':('https://github.com/RosettaCommons/RFD4-Proteina/blob/main/docs/examples/python_api_tutorial.ipynb','Enzyme motif scaffolding based on the annotated-CIF tutorial. Specify motif residues, exact active-site atoms and ligand interaction roles in RFD4 task options; Boltz-2 provides an independent structure-prediction step.'),
    'pxdesign':('https://github.com/bytedance/PXDesign#-quick-start','Binder Design Context feeds supported target-site annotations into PXDesign, followed by ProteinMPNN and independent AF2 Initial Guess and Protenix evaluation branches.'),
    'rfdiffusion':('https://github.com/RosettaCommons/RFdiffusion#sequence-design-for-binders','Binder Design Context supplies supported target-site annotations, then ProteinMPNN designs sequences followed by target-templated AF2 Initial Guess. The authors also permit ProteinMPNN without FastRelax; this template uses that option.'),
    'genie3':('https://github.com/aqlaboratory/genie3#application-3-binder-design','Binder Design Context supplies supported target-site annotations. One ProteinMPNN sequence per backbone is followed by AF2 target-template evaluation with five models and twenty recycles. Studio uses its AF2 Initial Guess adapter; the authors use ColabFold template mode.'),
    'protpardelle':('https://github.com/ProteinDesignLab/protpardelle-1c#sampling','Structure generation, eight ProteinMPNN sequences per backbone, then ESMFold self-consistency evaluation. The starter task is unconditional generation; switch to a conditioned task in the generator form.'),
    'esmfold2_binder':('https://github.com/Biohub/esm/tree/main/cookbook/tutorials','ESMFold2 Binder Design performs gradient-guided sequence optimization with its built-in ESMFold2 and ESMC scoring. Its candidate output can be sent through ProteinMPNN and then any compatible independent structure predictor; edit or replace these downstream starter steps on the canvas.'),
    'all_generators_boltz2':('https://github.com/RosettaCommons/RFdiffusion','Miniprotein binder workflow: branch from one Miniprotein Design Context into each available generator, use compact 60–100 residue designs where that engine exposes a binder-length range, use ProteinMPNN only for backbone-only outputs, preserve native co-designed sequences, optionally create interface-fixed SolubleMPNN variants alongside parents, then predict with Boltz-2 and calculate ipSAE and Rosetta interface metrics. SolubleMPNN is trained on soluble proteins and does not guarantee experimental solubility. Each generator receives only annotations it supports.'),
    'vhh_design':('https://github.com/Biohub/esm/tree/main/cookbook/tutorials','VHH-focused workflow using only engines with an explicit VHH or nanobody mode: BindCraft2 VHH scaffold with CDR edit regions, BoltzGen nanobody task, and ESMFold2 Binder Design in VHH mode with a selectable framework. Their original sequences pass directly to Boltz-2 and interface analysis. Use the SAbR/AbMPNN CDR-redesign workflow when explicit redesign is needed. Hotspot and coldspot annotations are passed only to compatible generator paths.'),
    'cofold_protein':('https://github.com/google-deepmind/alphafold3','Compare the registered cofolding models that accept protein sequence inputs. ESMFold2 and other sequence-only engines are included for exploratory multimers; engines that require a target structure become runnable when one is provided.'),
    'cofold_protein_protein':('https://github.com/google-deepmind/alphafold3','Compare the registered protein–protein cofolding models. Enter target and partner sequences; add a target PDB path for AlphaFold2 Initial Guess and BoltzGen Fold, which require a structure template.'),
    'cofold_protein_ligand':('https://github.com/google-deepmind/alphafold3','Compare protein–ligand models that accept CCD codes or SMILES. Chai-1 accepts SMILES ligands; engines without ligand support are omitted.'),
    'cofold_protein_dna':('https://github.com/google-deepmind/alphafold3','Compare registered models whose molecule input accepts DNA. Protein-only cofolding engines are omitted.'),
    'cofold_protein_rna':('https://github.com/google-deepmind/alphafold3','Compare registered models whose molecule input accepts RNA. Protein-only cofolding engines are omitted.'),
    'cofold_protein_macrocyclic':('https://github.com/MatthiasZep/boltz','Compare models with explicit cyclic-protein support for a protein–macrocyclic-peptide complex. The current shared engine profile advertises native cyclic chains for Boltz-2.'),
}

COFOLDING_TASK_TEMPLATES = {
    'cofold_protein': ('protein', 'Protein monomer', 'Single-chain protein folding'),
    'cofold_protein_protein': ('protein_protein', 'Protein / protein', 'Protein–protein complex prediction'),
    'cofold_protein_ligand': ('protein_ligand', 'Protein / ligand', 'Protein–small-molecule complex prediction'),
    'cofold_protein_dna': ('protein_dna', 'Protein / DNA', 'Protein–DNA complex prediction'),
    'cofold_protein_rna': ('protein_rna', 'Protein / RNA', 'Protein–RNA complex prediction'),
    'cofold_protein_macrocyclic': ('protein_macrocyclic', 'Protein / macrocyclic peptide', 'Cyclic-peptide complex prediction'),
}


def _cofold_model_kinds(task_type: str) -> list[str]:
    return [
        kind for kind, spec in NODE_CATALOG.items()
        if spec.get('category') == 'Structure prediction'
        and 'molecule_task' in (spec.get('inputs') or [{}])[0].get('accepts', [])
        and task_type in spec.get('molecule_tasks', [])
    ]


ACTIVE_LEARNING_TEMPLATE_VERSION = 8
ACTIVE_LEARNING_LAYOUT = {
    "active_seed": {"x": 80, "y": 40, "width": 320, "height": 150},
    "active_library": {"x": 760, "y": 40, "width": 320, "height": 150},
    "active_target": {"x": 455, "y": 215, "width": 230, "height": 110},
    "active_docking": {"x": 80, "y": 330, "width": 320, "height": 180},
    "active_select": {"x": 760, "y": 330, "width": 320, "height": 180},
    "active_accumulate": {"x": 80, "y": 610, "width": 320, "height": 180},
    "active_predict": {"x": 760, "y": 610, "width": 320, "height": 180},
    "active_decision": {"x": 80, "y": 870, "width": 320, "height": 240},
    "active_train": {"x": 760, "y": 900, "width": 320, "height": 180},
    "active_binder_rule": {"x": 455, "y": 930, "width": 230, "height": 120},
    "active_results": {"x": 80, "y": 1220, "width": 320, "height": 130},
}


def new_graph(template="foundry") -> dict[str, Any]:
    graph = _template_graph(template)
    # Built-in templates used empty pass-through annotation blocks. Existing
    # saved drafts and run snapshots continue to use their original graph.
    annotations = [node for node in graph["nodes"] if node["data"]["kind"] == "binder_context"]
    for node in annotations:
        if any(node["data"]["params"].values()):
            continue
        node_id = node["id"]
        inlet, = (edge for edge in graph["edges"] if edge["target"] == node_id)
        target = next(item for item in graph["nodes"] if item["id"] == inlet["source"])
        for edge in graph["edges"]:
            if edge["source"] == node_id:
                edge.update(source=inlet["source"], sourceHandle=inlet.get("sourceHandle", "out"))
        graph["nodes"].remove(node)
        graph["edges"].remove(inlet)
        column = node["position"]["x"]
        for item in graph["nodes"]:
            if item["position"]["x"] > column:
                item["position"]["x"] -= column - target["position"]["x"]
    return graph


def _template_graph(template) -> dict[str, Any]:
    if template == "docked_pose_shortlist":
        from mn_molecular_design_studio.docked_pose_shortlist import NAME

        nodes = [("docked_pose_source", 40, 200, {"pose_limit_per_run": 0}),
                 ("docked_pose_assess", 360, 200, {}), ("docked_pose_rank", 680, 200, {}),
                 ("results", 1000, 200, {})]
        links = [("docked_pose_source", "docked_pose_assess"), ("docked_pose_assess", "docked_pose_rank"),
                 ("docked_pose_rank", "results")]
        return clean_graph({"schema_version": SCHEMA, "id": uuid.uuid4().hex, "name": NAME, "template_id": template,
            "nodes": [{"id": kind, "type": "studio", "position": {"x": x, "y": y},
                       "data": {"kind": kind, "label": NODE_CATALOG[kind]["label"], "params": params}}
                      for kind, x, y, params in nodes],
            "edges": [{"id": f"{source}-to-{target}", "source": source, "target": target,
                       "sourceHandle": "out", "targetHandle": "in"} for source, target in links],
            "candidate_execution": {"mode": "sharded", "placement": "auto", "batch_size": 500, "cpu_cores": 6,
                                    "max_in_flight": 16, "failure_policy": "partial"},
            "viewport": {"x": 0, "y": 0, "zoom": .72}})
    if template in {"md_analysis", "md_simulation", "opengbsa_analysis"}:
        kinds, name = {
            "md_analysis": (["md_source", "md_analysis", "results"], "Saved MD run → MD Analysis → Results"),
            "md_simulation": (["tile_complex_prepare", "tile_md_openmm", "md_analysis", "results"],
                              "Complex Preparation → OpenMM → MD Analysis → Results"),
            "opengbsa_analysis": (["md_source", "tile_opengbsa", "results"], "Saved MD run → OpenGBSA → Results"),
        }[template]
        return clean_graph({"schema_version": SCHEMA, "id": uuid.uuid4().hex,
            "name": name, "template_id": template,
            "nodes": [{"id": kind, "type": "studio", "position": {"x": 50 + 350 * index, "y": 160},
                "data": {"kind": kind, "label": NODE_CATALOG[kind]["label"], "params": {}}}
                for index, kind in enumerate(kinds)],
            "edges": [{"id": "md-edge-" + str(index), "source": kinds[index], "target": kinds[index + 1],
                "sourceHandle": "out", "targetHandle": {"tile_md_openmm": "complex", "tile_opengbsa": "trajectory"}
                .get(kinds[index + 1], "in")}
                for index in range(len(kinds) - 1)],
            "viewport": {"x": 0, "y": 0, "zoom": .8}})
    if template == "accepted_complex_analysis":
        kinds = ["project_design_source", "candidate_merge", "shared_filter", "complex_analysis", "biotite_interface", "results"]
        nodes = []
        for index, kind in enumerate(kinds):
            spec = NODE_CATALOG[kind]
            params = {item["name"]: copy.deepcopy(item["default"]) for item in spec["fields"]}
            if kind == "shared_filter":
                params.update(binder_format="miniprotein", target_type="auto")
            nodes.append({"id": kind, "type": "studio", "position": {"x": 50 + 330 * index, "y": 180},
                          "data": {"kind": kind, "label": spec["label"], "params": params}})
        return clean_graph({"schema_version": SCHEMA, "id": uuid.uuid4().hex,
            "name": "Historical Results → acceptance → Complex Analysis", "nodes": nodes,
            "edges": [{"id": f"edge-{index}", "source": kinds[index], "target": kinds[index + 1],
                       "sourceHandle": "out", "targetHandle": "in"} for index in range(len(kinds) - 1)],
            "viewport": {"x": 0, "y": 0, "zoom": .7}})
    if template in MODES:
        from mn_molecular_design_studio.candidate_pipeline import new_pipeline
        return new_pipeline(mode=template)
    if template == "multi_generator_binder":
        from mn_molecular_design_studio.candidate_pipeline import new_pipeline
        return clean_graph(new_pipeline())
    from mn_molecular_design_studio.scientific_tasks import TASKS, new_task_graph
    if template in TASKS:
        return new_task_graph(template)
    if template == "rfd4_binder_acceptance_campaign":
        # Reusable tile graph: the benchmark target and its hand-authored
        # condition YAML belong in a saved experiment, not in this starter.
        kinds = ["target", "rfd4", "candidate_merge", "shared_filter", "campaign_stop", "results"]
        labels = {
            "target": "Target input · structure",
            "rfd4": "RFD4 native binder workflow · task-specific settings",
            "candidate_merge": "Candidate collection · identity and provenance",
            "shared_filter": "Validation & Acceptance · automatic BindCraft2 profile",
            "campaign_stop": "Campaign objective · passing target and budgets",
            "results": "Results · native, acceptance and campaign outcomes",
        }
        positions = [(50 + index * 330, 180) for index in range(len(kinds))]
        nodes = []
        for index, (kind, position) in enumerate(zip(kinds, positions)):
            spec = NODE_CATALOG[kind]
            params = {item["name"]: copy.deepcopy(item["default"]) for item in spec["fields"]}
            if kind == "rfd4":
                params.update(num_designs=1000, length_min=70, length_max=110,
                              input_mode="guided", options_json=json.dumps({"refold": True}))
            elif kind == "shared_filter":
                params.update(binder_format="auto", target_type="auto", policy_profile="auto", rules=[])
            elif kind == "campaign_stop":
                params.update(passing_design_target=100, max_design_attempts=1000, designs_per_job=50,
                              max_concurrent_generation_jobs=4, max_concurrent_validations=4,
                              workstation_selection="eligible", gpu_selection="all")
            nodes.append({
                "id": f"{kind}-{index}", "type": "studio", "position": {"x": position[0], "y": position[1]},
                "data": {"kind": kind, "label": labels[kind], "params": params},
            })
        edges = [{"id": f"edge-{index}", "source": nodes[index]["id"], "sourceHandle": "out",
                  "target": nodes[index + 1]["id"], "targetHandle": "in"}
                 for index in range(len(nodes) - 1)]
        return clean_graph({
            "schema_version": SCHEMA, "id": uuid.uuid4().hex,
            "name": "RFD4 binder campaign · native refold → automatic acceptance",
            "workflow_mode": "native_complete", "template_id": template, "template_version": 1,
            "nodes": nodes, "edges": edges,
            "viewport": {"x": 0, "y": 0, "zoom": 0.7},
        })
    if template == "unidock_active_learning":
        kinds = ["active_library", "active_seed", "active_docking", "active_accumulate",
                 "active_binder_rule", "active_train", "active_predict", "active_select",
                 "active_decision", "active_results", "active_target"]
        nodes = []
        for index, kind in enumerate(kinds):
            position = ACTIVE_LEARNING_LAYOUT[kind]
            spec = NODE_CATALOG[kind]
            params = {item["name"]: copy.deepcopy(item["default"]) for item in spec["fields"]}
            nodes.append({"id": f"{kind}-{index}", "type": "studio", "position": {"x": position["x"], "y": position["y"]},
                          "data": {"kind": kind, "label": spec["label"], "params": params}})
        return clean_graph(restore_screening_connections({"schema_version": SCHEMA, "id": uuid.uuid4().hex,
                            "name": "Active-learning docking screen",
                            "nodes": nodes,
                            "viewport": {"x": 0, "y": 0, "zoom": 0.62},
                            "template_id": template, "template_version": ACTIVE_LEARNING_TEMPLATE_VERSION}))
    if template == "abmpnn_cdr_redesign":
        kinds = ["project_design_source", "sabr", "abmpnn", "boltz2", "sequence_qc", "results"]
        positions = [(60, 190), (370, 190), (680, 190), (990, 190), (1300, 80), (1610, 190)]
        nodes = []
        for index, (kind, position) in enumerate(zip(kinds, positions)):
            spec = NODE_CATALOG[kind]
            params = {f["name"]: copy.deepcopy(f["default"]) for f in spec["fields"]}
            if kind == "project_design_source":
                params.update(source_run_dir="", selected_candidate_ids=[])
            nodes.append({
                "id": f"{kind}-{index}", "type": "studio",
                "position": {"x": position[0], "y": position[1]},
                "data": {"kind": kind, "label": spec["label"], "params": params},
            })
        edges = [
            {"id": "edge-sabr", "source": nodes[0]["id"], "sourceHandle": "out", "target": nodes[1]["id"], "targetHandle": "in"},
            {"id": "edge-abmpnn", "source": nodes[1]["id"], "sourceHandle": "out", "target": nodes[2]["id"], "targetHandle": "in"},
            {"id": "edge-refold", "source": nodes[2]["id"], "sourceHandle": "out", "target": nodes[3]["id"], "targetHandle": "in"},
            {"id": "edge-qc", "source": nodes[3]["id"], "sourceHandle": "out", "target": nodes[4]["id"], "targetHandle": "in"},
            {"id": "edge-results", "source": nodes[4]["id"], "sourceHandle": "out", "target": nodes[5]["id"], "targetHandle": "in"},
        ]
        return clean_graph({
            "schema_version": SCHEMA, "id": uuid.uuid4().hex,
            "name": "Antibody CDR redesign · SAbR → AbMPNN → sequence analysis",
            "nodes": nodes, "edges": edges,
            "viewport": {"x": 0, "y": 0, "zoom": 0.72},
            "template_id": template,
        })
    if template in COFOLDING_TASK_TEMPLATES:
        task_type, task_label, task_description = COFOLDING_TASK_TEMPLATES[template]
        model_kinds = _cofold_model_kinds(task_type)
        nodes = []
        input_spec = NODE_CATALOG['cofold_input']
        input_params = {f['name']: copy.deepcopy(f['default']) for f in input_spec['fields']}
        input_params['task_type'] = task_type
        if task_type == 'protein_macrocyclic':
            input_params['cyclic_partner'] = True
        nodes.append({
            'id': 'cofold-input', 'type': 'studio', 'position': {'x': 50, 'y': 0},
            'data': {'kind': 'cofold_input', 'label': f'{task_label} Inputs',
                     'description': task_description + '. Set sequences and optional structure or molecule inputs.',
                     'params': input_params},
        })
        edges = []
        branch_gap = 225
        center_y = 70 + max(0, len(model_kinds) - 1) * branch_gap / 2
        nodes[0]['position']['y'] = center_y
        for index, kind in enumerate(model_kinds):
            spec = NODE_CATALOG[kind]
            params = {f['name']: copy.deepcopy(f['default']) for f in spec['fields']}
            y = 70 + index * branch_gap
            model_id = f'{kind}-{index}'
            result_id = f'results-{index}'
            nodes.extend([
                {'id': model_id, 'type': 'studio', 'position': {'x': 430, 'y': y},
                 'data': {'kind': kind, 'label': spec['label'], 'params': params}},
                {'id': result_id, 'type': 'studio', 'position': {'x': 850, 'y': y},
                 'data': {'kind': 'results', 'label': f'Results · {spec["label"]}',
                          'params': {f['name']: copy.deepcopy(f['default']) for f in NODE_CATALOG['results']['fields']}}},
            ])
            edges.extend([
                {'id': f'edge-cofold-input-{index}', 'source': 'cofold-input', 'sourceHandle': 'out', 'target': model_id, 'targetHandle': 'in'},
                {'id': f'edge-cofold-result-{index}', 'source': model_id, 'sourceHandle': 'out', 'target': result_id, 'targetHandle': 'in'},
            ])
        graph = {
            'schema_version': SCHEMA, 'id': uuid.uuid4().hex,
            'name': f'{task_label} · compare compatible cofolding models',
            'nodes': nodes, 'edges': edges,
            'viewport': {'x': 0, 'y': 0, 'zoom': 0.5},
            'template_id': template,
        }
        return clean_graph(graph)
    if template in {"rfd4_protein_binder", "rfd4_small_molecule", "rfd4_enzyme"}:
        task, label, description = {
            "rfd4_protein_binder": (
                "protein_binder", "RFD4 Protein Binder",
                "RFD4 co-designs sequence and structure. Optionally enable interface-fixed SolubleMPNN redesign, then run Boltz-2, scientific filters, Complex Analysis and registered interface measurements.",
            ),
            "rfd4_small_molecule": (
                "small_molecule_binder", "RFD4 Small-Molecule Pocket Design",
                "Design a protein around a ligand in an mmCIF complex, then independently predict the protein–ligand complex with Boltz-2. Atom restraints are prefilled for the tutorial’s 5ENI/5QA example; edit them for another structure.",
            ),
            "rfd4_enzyme": (
                "enzyme", "RFD4 Enzyme Motif Scaffolding",
                "Scaffold the tutorial’s 5ENI/5QA active-site motif around its ligand, then independently predict the resulting complex with Boltz-2. Update residue and atom names if using another structure.",
            ),
        }[template]
        kinds = ["target"]
        if task == "protein_binder":
            kinds.append("binder_context")
            kinds.extend(["rfd4", "ligandmpnn", "boltz2"])
        else:
            kinds.extend(["rfd4", "boltz2"])
        if task == "protein_binder":
            kinds.extend(["ipsae", "rosetta_metrics", "candidate_merge", "shared_filter",
                          "complex_analysis", "biotite_interface"])
        kinds.append("results")

        nodes = []
        for index, kind in enumerate(kinds):
            spec = NODE_CATALOG[kind]
            params = {f["name"]: copy.deepcopy(f["default"]) for f in spec["fields"]}
            if kind == "rfd4":
                params.update(task=task, input_mode="guided", num_designs=8)
                if task == "small_molecule_binder":
                    params.update(length_min=100, length_max=155)
                    params["options_json"] = json.dumps({
                        "ligand_pose": "generated",
                        "ligand_atoms_to_hold": "5QA:CL,5QA:CL1",
                        "ligand_interactions": [
                            {"interaction": "Hydrogen-bond donor", "ligand_atoms": "5QA:N"},
                            {"interaction": "Hydrogen-bond acceptor", "ligand_atoms": "5QA:O1,5QA:O"},
                        ],
                    }, indent=2)
                elif task == "enzyme":
                    params.update(length_min=150, length_max=200)
                    params["options_json"] = json.dumps({
                        "motif_residues": "A41,A36,A87",
                        "motif_atoms": "all",
                        "unindex_motif": True,
                        "ligand_pose": "generated",
                        "active_site_atoms": "A36:CG1 A87:OG1",
                        "ligand_atoms_to_hold": "5QA:CL,5QA:CL1",
                        "ligand_hbond_donors": "5QA:N",
                        "ligand_hbond_acceptors": "5QA:O1,5QA:O",
                    }, indent=2)
                else:
                    params["options_json"] = "{}"
            if kind == "ligandmpnn":
                params.update(sequence_stage="soluble_optimization", model_type="soluble_mpnn",
                              optimization_enabled=False, fix_interface_residues=True,
                              backend="shared_ligandmpnn")
            if kind == "complex_analysis":
                params["entry_mode"] = "accepted_only"
            if kind == "boltz2":
                params["write_full_pae"] = True
            nodes.append({
                "id": f"{kind}-{index}",
                "type": "studio",
                "position": {"x": 0, "y": 0},
                "data": {"kind": kind, "label": spec["label"], "params": params},
            })

        node_by_kind = {node["data"]["kind"]: node for node in nodes}
        if task == "protein_binder":
            protein_binder_layout = {
                "target": 40, "binder_context": 330, "rfd4": 620, "ligandmpnn": 910,
                "boltz2": 1200, "ipsae": 1490, "rosetta_metrics": 1780,
                "candidate_merge": 2070, "shared_filter": 2360, "complex_analysis": 2650,
                "biotite_interface": 2940, "results": 3230,
            }
            for kind, x in protein_binder_layout.items():
                node_by_kind[kind]["position"] = {"x": x, "y": 180}
            node_by_kind["binder_context"]["data"].update(
                label="Binder Design Context",
                description="Set target chains and optional hotspots. RFD4 receives the selected structure and hotspot annotations.",
            )
            node_by_kind["ligandmpnn"]["data"].update(
                label="Optional SolubleMPNN optimization",
                description="RFD4 already supplies the native binder sequence. Leave optimization disabled to pass it through unchanged; enabling optimization creates child variants while retaining the RFD4 parent.",
            )
            node_by_kind["shared_filter"]["data"].update(
                label="Scientific acceptance filters",
                description="Review predictive and interface measurements; accepted-only Complex Analysis follows this decision. Rejected and unresolved designs remain in Results.",
            )
        else:
            positions = [(40, 180), (390, 180), (740, 180), (1090, 180)]
            for node, position in zip(nodes, positions):
                node["position"] = {"x": position[0], "y": position[1]}

        pairs = list(zip(nodes, nodes[1:]))
        edges = [
            {"id": f"edge-rfd4-{index}", "source": source["id"], "sourceHandle": "out",
             "target": destination["id"], "targetHandle": "in"}
            for index, (source, destination) in enumerate(pairs)
        ]
        return clean_graph({
            "schema_version": SCHEMA,
            "id": uuid.uuid4().hex,
            "name": label + " · RFD4 → independent prediction" + (" + interface analysis" if task == "protein_binder" else ""),
            "nodes": nodes,
            "edges": edges,
            "viewport": {"x": 0, "y": 0, "zoom": 0.34 if task == "protein_binder" else 0.7},
            "template_id": template,
        })
    if template == "all_generators_boltz2":
        generator_kinds = ["rfd3", "rfdiffusion", "genie3", "pxdesign", "protpardelle", "bindcraft2_generator", "boltzgen_generator", "complexa_generator", "esm_binder"]
        kinds = ["target", "binder_context", *generator_kinds, "ligandmpnn", "boltz2", "ipsae", "rosetta_metrics", "results"]
        nodes = []
        for index, kind in enumerate(kinds):
            spec = NODE_CATALOG[kind]
            params = {f["name"]: copy.deepcopy(f["default"]) for f in spec["fields"]}
            if kind in generator_kinds:
                if "num_designs" in params:
                    params["num_designs"] = 1
                if "binder_length" in params and kind != "esm_binder":
                    params["binder_length"] = "60-100"
                if kind in {"rfdiffusion", "genie3", "protpardelle"}:
                    params["task"] = "binder"
                if kind == "complexa_generator":
                    params["pipeline_task"] = "protein_binder"
                if kind == "esm_binder":
                    params["binder_type"] = "miniprotein"
                if kind == "bindcraft2_generator":
                    params["modality"] = "binder"
                    params["scaffold_edits"] = ""
            if kind == "ligandmpnn":
                params["sequences"] = 1
                params["sequence_stage"] = "initial"
            if kind == "boltz2":
                params["write_full_pae"] = True
            nodes.append({
                "id": f"{kind}-{index}", "type": "studio",
                "position": {"x": 0, "y": 0},
                "data": {"kind": kind, "label": spec["label"], "params": params},
            })
        # Keep shared input and output steps centered on the parallel generator
        # branches. Placing them below the branches made the wires converge in
        # a long overlapping bundle and left most of the canvas unbalanced.
        branch_center_y = 50 + (len(generator_kinds) - 1) * 235 / 2
        nodes[0]["position"] = {"x": 40, "y": branch_center_y}
        nodes[1]["position"] = {"x": 400, "y": branch_center_y}
        nodes[1]["data"].update(
            label="Miniprotein Design Context",
            description="Define the target epitope for de novo miniprotein binders. Set hotspot residues the binder should contact and optional coldspots it should avoid. These annotations are inherited by each connected generator only when that engine supports them.",
        )
        for i, kind in enumerate(generator_kinds):
            nodes[i + 2]["position"] = {"x": 780, "y": 50 + i * 235}
        downstream = nodes[len(generator_kinds) + 2:]
        for i, node in enumerate(downstream):
            node["position"] = {"x": 1210 + i * 330, "y": branch_center_y}
        target, context = nodes[:2]
        edges = [{"id": "edge-target-context", "source": target["id"], "sourceHandle": "out", "target": context["id"], "targetHandle": "in"}]
        for i, node in enumerate(nodes[2:len(generator_kinds) + 2]):
            # Keep all generators in the same parallel stage. The context
            # node carries the shared structure; node_request removes any
            # annotations unsupported by an individual generator.
            edges.append({"id": f"edge-generator-input-{i}", "source": context["id"], "sourceHandle": "out", "target": node["id"], "targetHandle": "in"})
            edges.append({"id": f"edge-mpnn-{i}", "source": node["id"], "sourceHandle": "out", "target": downstream[0]["id"], "targetHandle": "in"})
        for i, (source, dest) in enumerate(zip(downstream, downstream[1:])):
            edges.append({"id": f"edge-analysis-{i}", "source": source["id"], "sourceHandle": "out", "target": dest["id"], "targetHandle": "in"})
        downstream[0]["data"]["label"] = "Initial sequences · ProteinMPNN or native"
        soluble = copy.deepcopy(downstream[0])
        soluble["id"] = "optional-soluble-mpnn"
        soluble["data"].update(label="Optional SolubleMPNN optimization")
        soluble["data"]["params"].update(sequence_stage="soluble_optimization", model_type="soluble_mpnn",
            optimization_enabled=False, fix_interface_residues=True, backend="shared_ligandmpnn")
        soluble["position"]["x"] += 300
        nodes.insert(nodes.index(downstream[0]) + 1, soluble)
        for item in downstream[1:]:
            item["position"]["x"] += 330
        next(e for e in edges if e["source"] == downstream[0]["id"])["source"] = soluble["id"]
        edges.append({"id": "edge-initial-soluble", "source": downstream[0]["id"], "sourceHandle": "out", "target": soluble["id"], "targetHandle": "in"})
        result = {
            "schema_version": SCHEMA, "id": uuid.uuid4().hex,
            "name": "Generator comparison → initial sequences → optional SolubleMPNN → Boltz-2 + analysis",
            "nodes": nodes, "edges": edges,
            "viewport": {"x": 0, "y": 0, "zoom": 0.42},
            "template_id": template, "template_version": 4,
        }
        return clean_graph(result)
    if template == "vhh_design":
        generator_kinds = ["bindcraft2_generator", "boltzgen_generator", "esm_binder"]
        kinds = ["target", "binder_context", *generator_kinds, "sabr", "boltz2", "ipsae", "rosetta_metrics", "results"]
        nodes = []
        for index, kind in enumerate(kinds):
            spec = NODE_CATALOG[kind]
            params = {f["name"]: copy.deepcopy(f["default"]) for f in spec["fields"]}
            if kind == "bindcraft2_generator":
                from mn_molecular_design_studio.engine.workflow_engine.workflows.bindcraft2 import BC2_SCAFFOLD_EDIT_DEFAULTS
                params.update(num_designs=1, modality="VHH", binder_length="", scaffold_edits=BC2_SCAFFOLD_EDIT_DEFAULTS["VHH"])
            elif kind == "boltzgen_generator":
                params.update(num_designs=1, task="nanobody", binder_length="100-130")
            elif kind == "esm_binder":
                params.update(num_designs=1, binder_type="vhh", binder_framework="auto")
            elif kind == "boltz2":
                params["write_full_pae"] = True
            nodes.append({
                "id": f"{kind}-{index}", "type": "studio", "position": {"x": 0, "y": 0},
                "data": {"kind": kind, "label": spec["label"], "params": params},
            })
        center_y = 250
        nodes[0]["position"] = {"x": 40, "y": center_y}
        nodes[1]["position"] = {"x": 360, "y": center_y}
        nodes[1]["data"].update(
            label="VHH Design Context",
            description="Set the target epitope for VHH design. Hotspots and coldspots flow to compatible generator nodes; ESMFold2 VHH mode uses its selected target chain and framework settings instead.",
        )
        nodes[2]["data"]["label"] = "BindCraft2 VHH Generator"
        nodes[3]["data"]["label"] = "BoltzGen Nanobody Generator"
        nodes[4]["data"]["label"] = "ESMFold2 VHH Generator"
        nodes[2]["position"] = {"x": 700, "y": 20}
        nodes[3]["position"] = {"x": 700, "y": 260}
        nodes[4]["position"] = {"x": 700, "y": 500}
        downstream = nodes[len(generator_kinds) + 2:]
        for index, node in enumerate(downstream):
            node["position"] = {"x": 1040 + index * 320, "y": center_y}
        target, context = nodes[:2]
        edges = [{"id": "edge-target-context", "source": target["id"], "sourceHandle": "out", "target": context["id"], "targetHandle": "in"}]
        for index, node in enumerate(nodes[2:len(generator_kinds) + 2]):
            edges.append({"id": f"edge-vhh-input-{index}", "source": context["id"], "sourceHandle": "out", "target": node["id"], "targetHandle": "in"})
            edges.append({"id": f"edge-vhh-predict-{index}", "source": node["id"], "sourceHandle": "out", "target": downstream[0]["id"], "targetHandle": "in"})
        for index, (source, dest) in enumerate(zip(downstream, downstream[1:])):
            edges.append({"id": f"edge-vhh-analysis-{index}", "source": source["id"], "sourceHandle": "out", "target": dest["id"], "targetHandle": "in"})
        return clean_graph({
            "schema_version": SCHEMA, "id": uuid.uuid4().hex,
            "name": "VHH design · supported generators → Boltz-2 + analysis",
            "nodes": nodes, "edges": edges,
            "viewport": {"x": 0, "y": 0, "zoom": 0.62},
            "template_id": template, "template_version": 2,
        })
    kinds = ["target", "binder_context", "rfd3", "foundry_mpnn", "rf3", "results"] if template == "foundry" else ["target", "results"]
    if template == "bindcraft2":
        kinds = ["target", "binder_context", "bindcraft2", "results"]
    elif template == "boltzgen":
        kinds = ["target", "binder_context", "boltzgen", "results"]
    elif template in {"complexa","complexa_generated"}:
        kinds = ["complexa_generator" if template=="complexa" else "generation_source","ligandmpnn","rf3","results"]
    elif template == "esmfold2_binder":
        kinds = ["target", "esm_binder", "ligandmpnn", "rf3", "results"]
    engine=template.removesuffix('_generated')
    if engine == "peptide_trap":
        kinds = ["generation_source" if template.endswith("_generated") else "peptide_trap", "af2", "rosetta_metrics", "results"]
    elif engine == "kejia_idr":
        kinds = ["backbone_source" if template.endswith("_generated") else "kejia_idr", "ligandmpnn", "af2", "results"]
    elif engine == "rfdiffusion_beta_pairing":
        kinds = ["backbone_source" if template.endswith("_generated") else engine, "ligandmpnn", "af2", "results"]
    elif engine in generator_input.ENGINES:
        kinds=['backbone_source' if template.endswith('_generated') else engine,'ligandmpnn','esmfold' if engine=='protpardelle' else 'af2','results']
        if engine != 'protpardelle' and not template.endswith('_generated') and _uses_binder_context(engine):
            kinds = ['target', 'binder_context', *kinds]
        if engine=='pxdesign':kinds.insert(-1,'protenix')
    nodes = []
    for index, kind in enumerate(kinds):
        spec = NODE_CATALOG[kind]
        positions = [(70, 70), (390, 70), (390, 290), (70, 290), (70, 510)]
        x, y = positions[index] if index<len(positions) else (710,290+220*(index-5))
        nodes.append({"id": f"{kind}-{index}", "type": "studio", "position": {"x": x, "y": y},
                      "data": {"kind": kind, "label": spec["label"], "params": {f["name"]: copy.deepcopy(f["default"]) for f in spec["fields"]}}})
    if template == "esmfold2_binder":
        for node, x in zip(nodes, (50, 360, 670, 980, 1290)):
            node["position"] = {"x": x, "y": 180}
    elif engine in {"peptide_trap", "kejia_idr", "rfdiffusion_beta_pairing"}:
        for node, x in zip(nodes, (50, 370, 690, 1010)):
            node["position"] = {"x": x, "y": 180}
    elif 'binder_context' in kinds and engine != 'pxdesign':
        for index, node in enumerate(nodes):
            node['position'] = {'x': 50 + index * 330, 'y': 180}
    edges = [{"id": f"edge-{i}", "source": nodes[i]["id"], "sourceHandle": "out", "target": nodes[i+1]["id"], "targetHandle": "in"} for i in range(len(nodes)-1)] if template != "blank" else []
    if engine in generator_input.ENGINES:
        sequence=next(n for n in nodes if n['data']['kind']=='ligandmpnn')
        sequence['data']['params']['sequences']=8 if engine=='protpardelle' else 2 if engine=='rfdiffusion' else 1
        af2=next((n for n in nodes if n['data']['kind']=='af2'),None)
        if af2:
            af2['data']['params'].update(af2_validation_mode="conditioned_self_consistency", model_count=5 if engine=='genie3' else 1,num_recycles=20 if engine=='genie3' else 3,
                                       msa_source='single_sequence',use_binder_template=False,use_interface_template=False)
        if template == 'protpardelle':
            generator = next(n['data']['params'] for n in nodes if n['data']['kind'] == engine)
            defaults = generator_input.default_parameters(engine, 'unconditional')
            generator.update({key: value for key, value in defaults.items() if key in generator})
            generator.update(target_pdb='', target_chains='')
        if engine=='pxdesign':
            if 'binder_context' in kinds:
                by_kind = {node['data']['kind']: node for node in nodes}
                target = by_kind['target']
                context = by_kind['binder_context']
                generator = by_kind['pxdesign']
                sequence = by_kind['ligandmpnn']
                predictions = [node for node in nodes if node['data']['kind'] in {'af2', 'protenix'}]
                results = by_kind['results']
                target['position']={'x':50,'y':180};context['position']={'x':340,'y':180}
                generator['position']={'x':630,'y':180};sequence['position']={'x':920,'y':180}
                for prediction, y in zip(predictions, (50, 300)):
                    prediction['position']={'x':1210,'y':y}
                results['position']={'x':1510,'y':180}
                pairs=[(target,context),(context,generator),(generator,sequence),
                       *((sequence,prediction) for prediction in predictions),
                       *((prediction,results) for prediction in predictions)]
            else:
                a,b,c,d,r=nodes
                a['position']={'x':50,'y':170};b['position']={'x':380,'y':170};c['position']={'x':710,'y':50};d['position']={'x':710,'y':300};r['position']={'x':1040,'y':170}
                pairs=[(a,b),(b,c),(b,d),(c,r),(d,r)]
            edges=[{'id':f'edge-{i}','source':source['id'],'sourceHandle':'out','target':dest['id'],'targetHandle':'in'} for i,(source,dest) in enumerate(pairs)]
    if engine == "peptide_trap":
        next(node for node in nodes if node["data"]["kind"] == "af2")["data"]["params"].update(
            model_count=1, num_recycles=3, multimer=True, use_binder_template=False,
            use_interface_template=False, msa_source="single_sequence")
    if engine == "kejia_idr":
        for node in nodes:
            if node["data"]["kind"] == "ligandmpnn":
                node["data"]["params"].update(sequences=5, sampling_temp=0.1, omit_aas="CX")
            elif node["data"]["kind"] == "af2":
                node["data"]["params"].update(model_count=5, num_recycles=3, multimer=True,
                    use_binder_template=False, use_interface_template=False,
                    msa_source="single_sequence")
    if engine == "rfdiffusion_beta_pairing":
        sequence = next(n for n in nodes if n["data"]["kind"] == "ligandmpnn")
        sequence["data"]["params"]["sequences"] = 10
        af2 = next((n for n in nodes if n["data"]["kind"] == "af2"), None)
        if af2:
            af2["data"]["params"].update(
                model_count=1,
                num_recycles=3,
                multimer=True,
                use_binder_template=False,
                use_interface_template=False,
                msa_source="single_sequence",
            )
    result={"schema_version": SCHEMA, "id": uuid.uuid4().hex, "name": {"foundry": "Foundry binder design", "bindcraft2": "BindCraft2 design", "boltzgen": "BoltzGen design", "complexa":"Proteina-Complexa custom pipeline", "complexa_generated":"Continue generated designs", "esmfold2_binder":"ESMFold2 Binder Design → native sequence → RosettaFold3", "rfdiffusion_beta_pairing":"RFdiffusion β-pairing → ProteinMPNN → AF2 Initial Guess", "rfdiffusion_beta_pairing_generated":"Continue β-pairing backbones → ProteinMPNN → AF2 Initial Guess"}.get(template, generator_input.ENGINES[engine]['title']+' · author-inspired pipeline' if engine in generator_input.ENGINES else "Untitled pipeline"), "nodes": nodes, "edges": edges, "viewport": {"x": 0, "y": 0, "zoom": 0.75}}
    if engine == "kejia_idr":
        result["name"] = "Kejia IDR → ProteinMPNN → AlphaFold2 Initial Guess"
    elif engine == "peptide_trap":
        result["name"] = "Peptide Trap → AlphaFold2 → interface analysis"
    for node in nodes:
        if node["data"]["kind"] in {"ligandmpnn", "foundry_mpnn"}:
            node["data"]["params"]["sequence_stage"] = "initial"
            node["data"]["label"] = "Initial sequences · ProteinMPNN or native"
    if template in TEMPLATE_REFERENCES:result['template_id']=template
    return result


def upgrade_benchmark_refold_selection(graph: dict[str, Any]) -> dict[str, Any]:
    """Insert a visible selection step in drafts with the original benchmark wiring."""
    nodes = {node["id"]: node for node in graph["nodes"]}
    edges = graph["edges"]
    rewires = {}
    for result in nodes.values():
        if result["data"]["kind"] != "results" or not result["data"]["params"].get("publish_benchmark_refolds"):
            continue
        inputs = {nodes[edge["source"]]["data"]["kind"]: edge["source"] for edge in edges
                  if edge["target"] == result["id"] and edge["source"] in nodes}
        if not {"prediction_af3_cuda", "molecule_source", "ipsae", "rosetta_metrics"} <= inputs.keys():
            continue
        predictor = inputs["prediction_af3_cuda"]
        destinations = {result["id"], inputs["ipsae"], inputs["rosetta_metrics"]}
        direct = [edge for edge in edges if edge["source"] == predictor and edge["target"] in destinations]
        if len(direct) == len(destinations):
            rewires.setdefault(predictor, set()).update(edge["id"] for edge in direct)
    if not rewires:
        return graph

    graph = copy.deepcopy(graph)
    nodes = {node["id"]: node for node in graph["nodes"]}
    edge_ids = {edge["id"] for edge in graph["edges"]}
    for predictor, branches in rewires.items():
        selection_id = uuid.uuid5(uuid.NAMESPACE_URL, f"{graph['id']}/{predictor}/refold_select").hex
        edge_id = f"edge-{selection_id}"
        if selection_id in nodes or edge_id in edge_ids:
            raise ValueError("The benchmark selection step already exists. Connect it to ipSAE, Rosetta and Results.")
        position = nodes[predictor].get("position") or {}
        x, y = position.get("x", 0), position.get("y", 0)
        for node in graph["nodes"]:
            layout = node.get("position") or {}
            if layout.get("x", 0) > x:
                layout["x"] += 300
        graph["nodes"].append({"id": selection_id, "type": "studio", "position": {"x": x + 300, "y": y},
                               "data": {"kind": "refold_select", "label": "Select best refold", "params": {}}})
        for edge in graph["edges"]:
            if edge["id"] in branches:
                edge["source"] = selection_id
        graph["edges"].append({"id": edge_id, "source": predictor, "sourceHandle": "out",
                               "target": selection_id, "targetHandle": "in"})
    return graph


def migrate_template_graph(graph: dict[str, Any]) -> dict[str, Any]:
    """Migrate supported starter drafts while retaining explicit user settings."""
    kinds = {node.get("id"): node.get("data", {}).get("kind") for node in graph.get("nodes", [])}
    edges = graph.get("edges", [])
    old_collections = {
        source for source, kind in kinds.items() if kind == "candidate_merge"
        and (consumers := [edge for edge in edges if edge.get("source") == source])
        and all(kinds.get(edge.get("target")) == "ligand_pose_consensus" for edge in consumers)
        and (producers := [edge for edge in edges if edge.get("target") == source])
        and all(kinds.get(edge.get("source")) == "tile_pose_redocking" for edge in producers)
    }
    if old_collections:
        graph = copy.deepcopy(graph)
        for node in graph["nodes"]:
            if node["id"] in old_collections:
                node["data"].update(kind="ligand_pose_collection", params={})
        for edge in graph["edges"]:
            if edge.get("target") in old_collections:
                edge["sourceHandle"] = "pose_evidence"
    if graph.get("template_id") == "all_generators_boltz2" and graph.get("template_version") == 3:
        stages = [n for n in graph.get("nodes", []) if n.get("data", {}).get("kind") == "ligandmpnn"]
        defaults = {f["name"]: f["default"] for f in NODE_CATALOG["ligandmpnn"]["fields"]}
        defaults["sequences"] = 1
        if len(stages) == 1 and "sequence_stage" not in stages[0]["data"].get("params", {}) and all(
            value == defaults.get(key) for key, value in stages[0]["data"].get("params", {}).items()
        ):
            migrated = copy.deepcopy(graph)
            initial = next(n for n in migrated["nodes"] if n["id"] == stages[0]["id"])
            initial["data"]["params"]["sequence_stage"] = "initial"
            soluble = next(n for n in new_graph("all_generators_boltz2")["nodes"] if n["id"] == "optional-soluble-mpnn")
            soluble["id"] = "soluble-" + uuid.uuid4().hex[:8]
            soluble["position"] = {"x": initial["position"]["x"] + 300, "y": initial["position"]["y"]}
            for edge in migrated["edges"]:
                if edge["source"] == initial["id"]:
                    edge["source"] = soluble["id"]
            migrated["nodes"].append(soluble)
            migrated["edges"].append({"id": "initial-" + soluble["id"], "source": initial["id"], "target": soluble["id"], "sourceHandle": "out", "targetHandle": "in"})
            migrated["template_version"] = 4
            return migrated
        return graph
    if graph.get("template_id") == "vhh_design" and graph.get("template_version") in (None, 1):
        # Repair only the unmodified, implicit generic redesign in old starter drafts.
        # Explicitly configured redesign nodes remain the user's choice.
        candidates = [node for node in graph.get("nodes", []) if node.get("data", {}).get("kind") == "ligandmpnn"]
        if len(candidates) == 1:
            node = candidates[0]
            defaults = {item["name"]: item["default"] for item in NODE_CATALOG["ligandmpnn"]["fields"]}
            defaults["sequences"] = 1
            params = node["data"].get("params") or {}
            if all(value == defaults.get(key) for key, value in params.items()):
                migrated = copy.deepcopy(graph)
                replacement = next(item for item in migrated["nodes"] if item["id"] == node["id"])
                specification = NODE_CATALOG["sabr"]
                replacement["data"] = {"kind": "sabr", "label": specification["label"],
                    "params": {item["name"]: copy.deepcopy(item["default"]) for item in specification["fields"]}}
                migrated["template_version"] = 2
                return migrated
        return graph
    if graph.get("template_id") == "unidock_active_learning":
        if graph.get("template_version") == ACTIVE_LEARNING_TEMPLATE_VERSION:
            return graph
        canonical = new_graph("unidock_active_learning")
        existing = {node["data"]["kind"]: node for node in graph.get("nodes", [])}
        if set(existing) != set(ACTIVE_LEARNING_LAYOUT):
            return graph
        if graph.get("template_version") == 7:
            kinds = {node["id"]: node["data"]["kind"] for node in graph["nodes"]}
            legacy_ports = {(source, target): (out, inlet) for source, out, target, inlet in SCREENING_WIRES}
            edges = []
            for edge in graph["edges"]:
                old = _screening_wire(edge, kinds)
                ports = legacy_ports.get((old[0], old[2])) if old[1::2] == ("out", "in") else None
                edges.append({**edge, "sourceHandle": ports[0], "targetHandle": ports[1]} if ports else edge)
            return {**graph, "edges": edges, "template_version": ACTIVE_LEARNING_TEMPLATE_VERSION}
        migrated = copy.deepcopy(graph)
        seed = next(node for node in migrated["nodes"] if node["data"]["kind"] == "active_seed")
        library = existing["active_library"]["data"]["params"]
        if not seed["data"]["params"].get("centroid_manifest") and library.get("centroid_manifest"):
            seed["data"]["params"]["centroid_manifest"] = library["centroid_manifest"]
            seed["data"]["params"]["library_id"] = library.get("library_id", "")
        docking_params = next(node for node in migrated["nodes"]
                              if node["data"]["kind"] == "active_docking")["data"]["params"]
        template_version = int(graph.get("template_version") or 1)
        # Older active-learning drafts stored one CPU count directly on the
        # docking node. Worker resources now belong to each selected computer;
        # retaining the old field makes strict graph validation reject an
        # otherwise runnable saved draft.
        docking_params.pop("cpu_cores", None)
        if template_version < 5 and docking_params.get("batch_size") == 10_000:
            # Before v5 this was the fixed batch size for every round.
            docking_params["batch_size"] = 0
        elif template_version < 6 and docking_params.get("batch_size") == 1_000_000:
            # v5 introduced a default cap. Keep user-selected smaller caps,
            # but remove the old default so rounds follow the centroid sample.
            docking_params["batch_size"] = 0
        ids = {}
        for reference in canonical["nodes"]:
            node = next(n for n in migrated["nodes"] if n["data"]["kind"] == reference["data"]["kind"])
            ids[reference["id"]] = node["id"]
            node["position"] = copy.deepcopy(reference["position"])
            old_defaults = {"Annotated library", "Annotated compound library", "THRα receptor", "THRα receptor and docking box", "UniDock Pro · normal mode", "Predict across annotated library", "Predict across external library"}
            if node["data"].get("label") == NODE_CATALOG[node["data"]["kind"]]["label"] or node["data"].get("label") in old_defaults:
                node["data"]["label"] = reference["data"]["label"]
        migrated["edges"] = [{**edge, "source": ids[edge["source"]], "target": ids[edge["target"]]}
                             for edge in canonical["edges"]]
        migrated["template_version"] = ACTIVE_LEARNING_TEMPLATE_VERSION
        if migrated.get("name") == "THRα · UniDock Pro active-learning screen":
            migrated["name"] = canonical["name"]
        return migrated
    if graph.get("template_id") != "all_generators_boltz2" or graph.get("template_version") in (3, 4):
        return graph

    migrated = copy.deepcopy(graph)
    canonical = _template_graph("all_generators_boltz2")
    canonical_positions = {node["data"]["kind"]: node["position"] for node in canonical["nodes"]}
    nodes_by_kind = {}
    for node in migrated.get("nodes", []):
        nodes_by_kind.setdefault(node.get("data", {}).get("kind"), []).append(node)
        position = canonical_positions.get(node.get("data", {}).get("kind"))
        if position is not None:
            node["position"] = copy.deepcopy(position)

    target_nodes = nodes_by_kind.get("target", [])
    context_nodes = nodes_by_kind.get("binder_context", [])
    if not target_nodes or not context_nodes:
        return graph
    target_id, context_id = target_nodes[0]["id"], context_nodes[0]["id"]
    context = context_nodes[0]
    if context.get("data", {}).get("label") == "Binder Design Context":
        context["data"]["label"] = "Miniprotein Design Context"
    context["data"]["description"] = "Define the target epitope for de novo miniprotein binders. Set hotspot residues the binder should contact and optional coldspots it should avoid. These annotations are inherited by each connected generator only when that engine supports them."
    if migrated.get("name") in {
        "All generators → ProteinMPNN → Boltz-2 + analysis",
        "All generators → ProteinMPNN → Boltz-2 + interface analysis",
    }:
        migrated["name"] = "Miniprotein binder design → ProteinMPNN → Boltz-2 + interface analysis"
    generator_kinds = {
        "rfd3", "rfdiffusion", "genie3", "pxdesign", "protpardelle",
        "bindcraft2_generator", "boltzgen_generator", "complexa_generator", "esm_binder",
    }
    generator_ids = {
        node["id"] for kind in generator_kinds for node in nodes_by_kind.get(kind, [])
    }
    # Reuse existing edge IDs so the canvas history remains understandable.
    # If an old graph already has the context edge, remove its direct bypass.
    for generator_id in generator_ids:
        incoming = [edge for edge in migrated.get("edges", []) if edge.get("target") == generator_id]
        has_context_edge = any(edge.get("source") == context_id for edge in incoming)
        if has_context_edge:
            migrated["edges"] = [
                edge for edge in migrated["edges"]
                if not (edge.get("target") == generator_id and edge.get("source") == target_id)
            ]
        else:
            for edge in incoming:
                if edge.get("source") == target_id:
                    edge["source"] = context_id

    migrated["viewport"] = copy.deepcopy(canonical["viewport"])
    # Narrow untouched length defaults to the miniprotein template's compact
    # range while preserving any values the user already changed.
    for node in migrated.get("nodes", []):
        kind = node.get("data", {}).get("kind")
        params = node.get("data", {}).get("params", {})
        if kind not in generator_kinds or kind == "esm_binder" or "binder_length" not in params:
            continue
        default_length = next((item["default"] for item in NODE_CATALOG[kind]["fields"] if item["name"] == "binder_length"), None)
        if params.get("binder_length") == default_length:
            params["binder_length"] = "60-100"
    migrated["template_version"] = 3
    return clean_graph(migrate_template_graph(migrated))


def bindcraft2_native_overrides(params: dict) -> dict:
    """Validate existing native settings without allowing budget/mode changes."""
    def invalid_constant(value):
        raise ValueError(f"Nonfinite native setting: {value}.")
    try:
        settings = json.loads(params.get("engine_overrides_json", "{}"), parse_constant=invalid_constant)
    except (TypeError, ValueError) as exc:
        raise ValueError("Advanced native BindCraft2 settings must be a finite JSON object.") from exc
    if not isinstance(settings, dict):
        raise ValueError("Advanced native BindCraft2 settings must be a JSON object.")
    protected = {"max_trajectories", "number_of_final_designs", "workers_per_gpu", "trajectory_only"} & settings.keys()
    if protected:
        raise ValueError("Use the native tile controls for: " + ", ".join(sorted(protected)) + ".")
    try:
        json.dumps(settings, allow_nan=False)
    except ValueError as exc:
        raise ValueError("Advanced native BindCraft2 settings must be finite.") from exc
    return settings


def _layout_groups(groups, node_ids):
    """Keep presentation groups separate from the operations the runner schedules."""
    if not isinstance(groups, list) or len(groups) > 50:
        raise ValueError("A pipeline supports up to 50 canvas groups.")
    cleaned, used_ids, used_members = [], set(node_ids), set()
    for item in groups:
        if not isinstance(item, dict):
            raise ValueError("Invalid canvas group.")
        group_id, members = item.get("id"), item.get("members")
        if (not isinstance(group_id, str) or not re.fullmatch(r"group-[A-Za-z0-9_-]{1,90}", group_id)
                or group_id in used_ids or not isinstance(members, list) or len(members) > 100
                or any(not isinstance(member, str) for member in members)):
            raise ValueError("Invalid canvas group or membership.")
        used_ids.add(group_id)
        remaining = [member for member in dict.fromkeys(members) if member in node_ids]
        if len(remaining) < 2:
            continue
        if used_members.intersection(remaining):
            raise ValueError("A step can belong to one canvas group.")
        used_members.update(remaining)
        cleaned.append({"id": group_id, "name": str(item.get("name") or "Group").strip()[:80] or "Group",
                        "members": remaining, "collapsed": item.get("collapsed") is True})
    return cleaned


def clean_graph(graph: dict, *, execution_graph=False) -> dict:
    """Discard render state so saved definitions never contain execution results."""
    if not isinstance(graph, dict):
        raise ValueError("Pipeline graph must be an object.")
    graph = copy.deepcopy(graph)
    graph.setdefault("schema_version", SCHEMA)
    if not re.fullmatch(r"[a-f0-9]{32}", str(graph.get("id", ""))):
        raise ValueError("Pipeline ID must be a UUID hex string.")
    if graph.get("schema_version") != SCHEMA:
        raise ValueError("Unsupported pipeline graph schema.")
    if len(json.dumps(graph)) > (8_000_000 if execution_graph else 1_000_000):
        raise ValueError("Pipeline definition is too large.")
    nodes, edges = graph.get("nodes"), graph.get("edges")
    if execution_graph:
        from mn_molecular_design_studio.grouped_dataset_inputs import MAX_RUNTIME_STEPS, MAX_RUNTIME_EDGES
        limits = MAX_RUNTIME_STEPS, MAX_RUNTIME_EDGES
    else:
        limits = 100, 250
    if not isinstance(nodes, list) or not isinstance(edges, list) or len(nodes) > limits[0] or len(edges) > limits[1]:
        raise ValueError(f"A pipeline supports up to {limits[0]} nodes and {limits[1]} connections.")
    cleaned = []
    for node in nodes:
        if not isinstance(node, dict) or not re.fullmatch(r"[A-Za-z0-9_-]{1,100}", str(node.get("id", ""))):
            raise ValueError("Each node needs a unique, valid ID.")
        data = node.get("data") or {}
        kind = data.get("kind")
        if kind not in NODE_CATALOG:
            raise ValueError(f"Unknown pipeline node: {kind}.")
        params = data.get("params", {})
        if not isinstance(params, dict):
            raise ValueError("Node settings must be an object.")
        if kind=='protpardelle' and 'sequences' in params:
            kind='protpardelle_pipeline'
        if kind == 'boltz2':
            from mn_molecular_design_studio.prediction_configuration import boltz_settings
            params = boltz_settings(params, saved_graph=True)
        if kind == "prediction_localfold":
            params = localfold_step_parameters(params)
        if kind == "prediction_boltzgen_fold":
            # This runner always supplies target coordinates. Older canvases
            # showed a switch that could not disable that required input.
            params.pop("use_target_template", None)
        # Some older active-learning drafts already carry the current template
        # version but still have a pre-worker CPU field.
        if kind == "active_docking" and graph.get("template_id") == "unidock_active_learning":
            params.pop("cpu_cores", None)
        if kind == 'af2' and 'af2_validation_mode' not in params:
            upstream_kinds = {n.get('id'): n.get('data', {}).get('kind') for n in nodes}
            direct = any(e.get('target') == node['id'] and upstream_kinds.get(e.get('source')) == 'cofold_input' for e in edges)
            params['af2_validation_mode'] = 'target_only' if direct else 'conditioned_self_consistency'
        allowed = {f["name"] for f in NODE_CATALOG[kind]["fields"]} | ({"selected_candidate_ids"} if kind in {"design_source","generation_source","backbone_source","project_design_source"} else set())
        if kind in RFD4_ORIGINAL_DESIGN_NODES or kind == "bindcraft2":
            allowed.add("distributed_campaign")
        if kind == 'boltz2':
            allowed |= {'prediction_config_version', 'configuration_migration', 'write_full_pae'}
        # Migrate generation-only kinds from the previous small canvas forms.
        if kind=='rfdiffusion':params.pop('rfdiffusion_guidance_preset',None)
        if kind=='pxdesign':
            params.pop('use_deepspeed_evo_attention',None)
            params.pop('prepare_target_msa',None)
        if set(params) - allowed:
            raise ValueError(f"Unsupported settings for {NODE_CATALOG[kind]['label']}: {', '.join(sorted(set(params)-allowed))}.")
        if "distributed_campaign" in params:
            campaign = params["distributed_campaign"]
            if (kind not in RFD4_ORIGINAL_DESIGN_NODES and kind != "bindcraft2"
                    or not isinstance(campaign, dict) or campaign.get("enabled") is not True):
                raise ValueError("Distributed campaign settings are available only when enabled on a supported BindCraft2 or RFD4 tile.")
            if "_shared_objective" in campaign:
                raise ValueError("Shared-objective runtime context is generated by the graph executor and cannot be supplied in saved node settings.")
            from mn_molecular_design_studio.engine.workflow_engine.workflows.distributed_campaign import validate_campaign_config
            campaign = {**campaign, "generator_id": "bindcraft2" if kind == "bindcraft2" else "rfd4_proteina"}
            params["distributed_campaign"] = validate_campaign_config(campaign)
            if kind in RFD4_ORIGINAL_DESIGN_NODES and (params.get("task") != "protein_binder" or params.get("input_mode") not in {"guided", "guided_binder", "condition_spec"}):
                raise ValueError("RFD4 distributed campaigns support one guided or condition-spec protein-binder input.")
        if kind == "docked_pose_source" and "target_contacts" in params:
            from mn_molecular_design_studio.docked_pose_shortlist import normalize_contact_rules

            params["target_contacts"] = normalize_contact_rules(params["target_contacts"])
        if kind == "docked_pose_source" and isinstance(params.get("docking_sources"), list):
            for rule in params["docking_sources"]:
                if isinstance(rule, dict) and "source" in rule and "source_job" not in rule:
                    rule["source_job"] = rule.pop("source")
        if "selected_candidate_ids" in params and (not isinstance(params["selected_candidate_ids"], list) or not all(isinstance(v, str) for v in params["selected_candidate_ids"])):
            raise ValueError("Selected designs must be a list of candidate IDs.")
        selected_docking_poses = params.get("selected_docking_poses") if kind == "run_source" else None
        if selected_docking_poses is not None:
            if (not isinstance(selected_docking_poses, list) or not selected_docking_poses or len(selected_docking_poses) > 1000
                    or any(not isinstance(item, dict) or set(item) != {"source_job_reference", "pose_id"}
                           or not all(isinstance(item.get(key), str) and item[key] for key in ("source_job_reference", "pose_id"))
                           for item in selected_docking_poses)
                    or len({(item["source_job_reference"], item["pose_id"]) for item in selected_docking_poses}) != len(selected_docking_poses)):
                raise ValueError("Explicit docking selections must contain unique source job and pose identities.")
        for f in NODE_CATALOG[kind]["fields"]:
            if f["name"] not in params:
                # A nested override belongs to this step, never to the catalog.
                params[f["name"]] = copy.deepcopy(f["default"])
            value = params[f["name"]]
            if f["type"] == "number":
                if value is None and f.get("nullable"):
                    continue
                if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                    raise ValueError(f"{f['label']} must be a finite number.")
                if "min" in f and value < f["min"] or "max" in f and value > f["max"]:
                    raise ValueError(f"{f['label']} is outside its supported range.")
                if (f.get("integer") or isinstance(f["default"], int)) and not float(value).is_integer():
                    raise ValueError(f"{f['label']} must be a whole number.")
            elif f["type"] == "boolean" and type(value) is not bool:
                raise ValueError(f"{f['label']} must be true or false.")
            elif f["type"] == "text" and not isinstance(value, str):
                raise ValueError(f"{f['label']} must be text.")
            elif f['type']=='json' and not isinstance(value,list) and not (kind == 'run_source' and f['name'] == 'selected_docking_poses' and value is None):
                raise ValueError(f"{f['label']} must be a list.")
            elif f["type"] == "object" and not isinstance(value, dict):
                raise ValueError(f"{f['label']} must be a JSON object.")
            if f["type"] == "select" and not any(
                type(value) is type(option) and value == option for option in f["options"]
            ):
                raise ValueError(f"Unsupported {f['label']}.")
        if kind == "md_source" and params["md_selections"]:
            from mn_molecular_design_studio.md_pipeline import source_selections

            params.update(source_selections(params)[0])
        if kind == "molecule_source":
            from mn_molecular_design_studio.grouped_dataset_inputs import normalize
            if selection := normalize(params.pop("grouped_inputs", {})):
                params.update(grouped_inputs=selection, source_run_dir="")
        if kind in {"bindcraft2", "bindcraft2_generator", "turbocraft2"}:
            bindcraft2_native_overrides(params)
        if kind in {"rfd4_full", "rfd4_engine"}:
            rfd4_node_options(kind, params["options_json"])
        if kind in RFD4_ORIGINAL_DESIGN_NODES:
            for name in ("avoid_structures", "also_bind_structures"):
                if len(params[name]) > 128 or any(not isinstance(path, str) or not path.strip() for path in params[name]):
                    raise ValueError("RFD4 secondary structures must be a list of up to 128 file paths.")
        if kind in RFD4_FOLDING_NODES:
            sampling = folding_sampling_overrides(params.pop("sampling_options"), cuda=kind == "rfd4_fold_cuda")
            if sampling:
                params["sampling_options"] = sampling
        if kind == "rfd4_fold":
            params["batch_size"] = int(params["batch_size"])
            for name, default in MODEL_COMPUTE_DEFAULTS.items():
                if params[name] == default:
                    params.pop(name)
        pos = node.get("position") or {}
        position = {axis: float(pos.get(axis, 0)) for axis in ("x", "y")}
        if not all(math.isfinite(v) and abs(v) < 1e7 for v in position.values()):
            raise ValueError("Node positions must be finite.")
        description = data.get("description")
        if description is not None and not isinstance(description, str):
            raise ValueError("Node descriptions must be text.")
        node_data = {"kind": kind, "label": str(data.get("label") or NODE_CATALOG[kind]["label"])[:100], "params": params}
        if data.get("interface_overrides") is not None:
            from mn_molecular_design_studio.binder_pipeline import accepts_interface_overrides, interface_fields

            overrides = data["interface_overrides"]
            supported = interface_fields(kind)
            if (not accepts_interface_overrides(kind) or not isinstance(overrides, dict)
                    or set(overrides) - {"hotspots", "coldspots", "target_chains"}
                    or any(not isinstance(value, str) or len(value) > 10_000
                           or (key == "target_chains" and not value.strip())
                           or (key not in (*supported, "target_chains") and value.strip()) for key, value in overrides.items())):
                raise ValueError(f"Invalid interface selections for {NODE_CATALOG[kind]['label']}.")
            node_data["interface_overrides"] = {key: value.strip() for key, value in overrides.items()}
        if "enabled" in data or "retained_run_dir" in data:
            if NODE_CATALOG[kind]["category"] not in {"Design engine", "Design pipeline", "Structure prediction"}:
                raise ValueError("Branch controls apply to generator and predictor nodes only.")
            if type(data.get("enabled", True)) is not bool or not isinstance(data.get("retained_run_dir", ""), str):
                raise ValueError("Branch enabled must be boolean and retained_run_dir must be a path string.")
            node_data.update(enabled=data.get("enabled", True), retained_run_dir=data.get("retained_run_dir", ""))
        if 'evidence_namespace' in data:
            if NODE_CATALOG[kind]['category'] != 'Structure prediction' or not re.fullmatch(r'[A-Za-z0-9_-]{1,100}', str(data['evidence_namespace'])):
                raise ValueError('Prediction evidence namespace must be a valid identifier.')
            node_data['evidence_namespace'] = data['evidence_namespace']
        if data.get("execution") is not None:
            from mn_molecular_design_studio.candidate_execution import policy
            node_data["execution"] = policy(data["execution"])
        if description and description.strip():
            node_data["description"] = description.strip()[:1000]
        cleaned.append({"id": node["id"], "type": "studio", "position": position, "data": node_data})
    viewport = graph.get("viewport") or {"x": 0, "y": 0, "zoom": 1}
    if not isinstance(viewport, dict) or any(isinstance(viewport.get(k), bool) or not isinstance(viewport.get(k), (float, int)) or not math.isfinite(viewport[k]) for k in ("x", "y", "zoom")) or not .05 <= viewport["zoom"] <= 5:
        raise ValueError("Invalid canvas viewport.")
    kinds_by_id = {node["id"]: node.get("data", {}).get("kind") for node in nodes}
    groups = _layout_groups(graph.get("layout_groups", []), kinds_by_id)
    return {"schema_version": SCHEMA, "id": graph["id"], "name": str(graph.get("name") or "Untitled pipeline")[:160], "nodes": cleaned,
            **({"layout_groups": groups} if groups else {}),
            "edges": [{k: edge[k] for k in ("id", "source", "target", "sourceHandle", "targetHandle") if k in edge}
                      | ({"loop_back": True} if edge.get("loop_back") is True or _screening_wire(edge, kinds_by_id) == SCREENING_FEEDBACK else {})
                      for edge in edges if isinstance(edge, dict)],
            **({"candidate_execution": __import__("mn_molecular_design_studio.candidate_execution", fromlist=["policy"]).policy(graph["candidate_execution"])} if "candidate_execution" in graph else {}),
            **({'workflow_mode': graph['workflow_mode']} if graph.get('workflow_mode') in MODES else {}),
            "viewport": viewport,**({'template_id':graph['template_id']} if graph.get('template_id') in SUPPORTED_TEMPLATE_IDS else {}),
            **({'task_configuration': copy.deepcopy(graph['task_configuration'])}
               if isinstance(graph.get('task_configuration'), dict) else {}),
            **({'shared_campaign': copy.deepcopy(graph['shared_campaign'])}
               if isinstance(graph.get('shared_campaign'), dict) else {}),
            **({'template_version':graph['template_version']} if type(graph.get('template_version')) is int and (
                graph.get('template_id') == 'all_generators_boltz2' and 1 <= graph['template_version'] <= 4
                or graph.get('template_id') == 'vhh_design' and graph['template_version'] == 2
                or graph.get('template_id') == 'unidock_active_learning' and 2 <= graph['template_version'] <= ACTIVE_LEARNING_TEMPLATE_VERSION) else {})}


def _validate_active_library_selection(screening, seed):
    if not screening.get("library_id") or not screening.get("feature_manifest"):
        raise ValueError("Choose the compound screening library and its fingerprint dataset.")
    if not seed.get("library_id") or not seed.get("centroid_manifest"):
        raise ValueError("Choose the initial centroid library and its centroid dataset independently.")


def validate_active_library_sources(screening: dict, seed: dict) -> tuple[dict, dict]:
    """Independent datasets share the model's fingerprint contract, not an ID namespace."""
    from mn_molecular_design_studio.external_libraries import read_feature_manifest
    _validate_active_library_selection(screening, seed)
    try:
        _path, features = read_feature_manifest(screening["feature_manifest"])
        centroids = json.loads(Path(seed["centroid_manifest"]).read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise ValueError("A selected fingerprint or centroid manifest is unavailable or invalid.") from exc
    if centroids.get("schema_version") != "studio.library-centroids.v2" or centroids.get("status") != "completed":
        raise ValueError("Choose a completed centroid manifest.")
    if features.get("library_id") != screening["library_id"]:
        raise ValueError("The fingerprint dataset must belong to its selected screening library.")
    if centroids.get("library_id") != seed["library_id"]:
        raise ValueError("The centroid dataset must belong to its selected centroid source library.")
    left, right = features.get("fingerprint_spec", {}), centroids.get("fingerprint_spec", {})
    required = ("algorithm", "bits", "radius", "use_chirality", "use_features")
    if any(key not in spec for spec in (left, right) for key in required):
        raise ValueError("Both datasets must declare their Morgan fingerprint settings.")
    if left["bits"] != 1024 or right["bits"] != 1024:
        raise ValueError("Both model inputs require 1024-bit Morgan fingerprints.")
    differences = [key for key in (*required, "hydrogen_policy", "standardization") if left.get(key) != right.get(key)]
    if differences:
        raise ValueError("Centroid and screening fingerprints must use compatible settings: " + ", ".join(differences) + ".")
    return features, centroids


def resolve_pipeline_target_type(nodes: dict, incoming: dict, node_id: str) -> str | None:
    """Resolve a filter's Auto target profile from its connected graph inputs."""
    from mn_molecular_design_studio.validation_acceptance import TARGET_TYPES, infer_target_type

    node = nodes.get(node_id) or {}
    params = (node.get("data") or {}).get("params") or {}
    selected = params.get("target_type")
    if selected in TARGET_TYPES:
        return selected

    pending = list(incoming.get(node_id, []))
    ancestors = set()
    while pending:
        ancestor = pending.pop()
        if ancestor in ancestors:
            continue
        ancestors.add(ancestor)
        pending.extend(incoming.get(ancestor, []))

    target_params = []
    workflow_params = []
    for ancestor in ancestors:
        data = (nodes.get(ancestor) or {}).get("data") or {}
        kind = data.get("kind")
        node_params = data.get("params") or {}
        if kind == "target":
            if node_params.get("target_input") == "idr":
                return "fasta_idr"
            if node_params.get("target_type") in TARGET_TYPES:
                return node_params["target_type"]
            target_params.append(node_params)
        elif kind in NODE_CATALOG and NODE_CATALOG[kind]["category"] in {"Design engine", "Design pipeline"}:
            workflow_params.append(node_params)
    return infer_target_type({}, {"target_inputs": target_params, "generator_inputs": workflow_params})


def resolve_pipeline_binder_format(nodes: dict, incoming: dict, node_id: str) -> str | None:
    """Resolve a filter's Auto binder format from connected design-task provenance."""
    from mn_molecular_design_studio.validation_acceptance import BINDER_FORMATS, infer_binder_format

    node = nodes.get(node_id) or {}
    params = (node.get("data") or {}).get("params") or {}
    selected = params.get("binder_format")
    if selected in BINDER_FORMATS:
        return selected

    pending = list(incoming.get(node_id, []))
    ancestors = set()
    while pending:
        ancestor = pending.pop()
        if ancestor in ancestors:
            continue
        ancestors.add(ancestor)
        pending.extend(incoming.get(ancestor, []))

    workflow_params = []
    for ancestor in ancestors:
        data = (nodes.get(ancestor) or {}).get("data") or {}
        kind = data.get("kind")
        if kind in NODE_CATALOG and NODE_CATALOG[kind]["category"] in {"Design engine", "Design pipeline"}:
            workflow_params.append(data.get("params") or {})
    inferred = infer_binder_format({}, {"generator_inputs": workflow_params})
    if inferred:
        return inferred
    # Generic protein-binder generators with no modality/task control have
    # historically used the miniprotein profile. A named but unrecognized task
    # (for example RFD4's generic antibody task) remains deliberately ambiguous.
    has_task_or_format = any(
        any(params.get(key) not in (None, "", "auto") for key in
            ("task", "design_task", "task_type", "modality", "modalities", "binder_format", "binder_type"))
        for params in workflow_params
    )
    return None if has_task_or_format else "miniprotein"


def pipeline_filter_source_tools(nodes: dict, incoming: dict, node_id: str) -> list[str]:
    """Return registered upstream design-tool IDs in stable graph order."""
    pending = list(incoming.get(node_id, []))
    ancestors = set()
    while pending:
        ancestor = pending.pop()
        if ancestor in ancestors:
            continue
        ancestors.add(ancestor)
        pending.extend(incoming.get(ancestor, []))
    tools = set()
    for ancestor in ancestors:
        kind = (nodes.get(ancestor) or {}).get("data", {}).get("kind")
        if kind not in NODE_CATALOG or NODE_CATALOG[kind]["category"] not in {"Design engine", "Design pipeline"}:
            continue
        route = workflow_capability(kind)
        if route.get("tool"):
            tools.add(str(route["tool"]))
    return sorted(tools)


def _validate_shared_campaign(graph: dict, nodes: dict, incoming: dict) -> dict | None:
    raw = graph.get("shared_campaign")
    if raw is None:
        return None
    if not isinstance(raw, dict) or raw.get("enabled") is not True:
        raise ValueError("shared_campaign must be an enabled shared objective configuration.")
    from mn_molecular_design_studio.campaign_objectives import normalize_objective
    raw = normalize_objective(raw)
    objective_type = raw['objective_type']
    unique_accepted = raw.get('unique_accepted', True)
    if type(unique_accepted) is not bool or objective_type == 'accepted' and not unique_accepted:
        raise ValueError('Passing-design objectives count unique sequences; generated-design objectives retain every candidate.')
    allowed = {
        "enabled", "generator_nodes", "accepted_target", "generated_target", "max_attempts",
        "max_concurrent_jobs", "max_concurrent_generation_jobs",
        "max_concurrent_validations", "max_compute_seconds", "validation_stages",
        "generator_limits", "target_node", "objective_type", "unique_accepted",
        "workstation_selection", "max_runtime_seconds", "deadline_at", "acceptance_node",
    }
    if set(raw) - allowed:
        raise ValueError("Shared campaign has unsupported setting(s): " + ", ".join(sorted(set(raw) - allowed)) + ".")
    branches = raw.get("generator_nodes")
    if (not isinstance(branches, list) or not branches
            or any(not isinstance(value, str) or value not in nodes for value in branches)
            or len(set(branches)) != len(branches)):
        raise ValueError("Select one or more distinct existing design branches for the campaign objective.")
    target_field = 'accepted_target' if objective_type == 'accepted' else 'generated_target'
    target_count = raw.get(target_field, raw.get('accepted_target') if objective_type == 'generated' else None)
    if objective_type != 'time' and (type(target_count) is not int or target_count < 1):
        raise ValueError(f"Shared {target_field} must be a positive integer.")
    if type(raw.get("max_attempts")) is not int or raw["max_attempts"] < (target_count or 1):
        raise ValueError("Shared max_attempts must be at least the campaign objective target.")

    def positive(name: str, default: int) -> int:
        value = raw.get(name, default)
        if type(value) is not int or value < 1:
            raise ValueError(f"Shared {name} must be a positive integer.")
        return value

    max_jobs = positive("max_concurrent_jobs", 2)
    max_generation = positive("max_concurrent_generation_jobs", max_jobs)
    max_validations = positive("max_concurrent_validations", max_jobs)
    if max_generation > max_jobs or max_validations > max_jobs:
        raise ValueError("Shared generation and validation concurrency must each fit within max_concurrent_jobs.")
    workstation_selection = str(raw.get("workstation_selection", "auto")).strip().lower()
    if workstation_selection not in {"auto", "eligible", "local"}:
        raise ValueError("Shared workstation_selection must be auto, eligible, or local.")
    compute = raw.get("max_compute_seconds")
    if compute is not None and (type(compute) not in {int, float} or not math.isfinite(float(compute)) or compute <= 0):
        raise ValueError("Shared max_compute_seconds must be finite and positive when provided.")
    if objective_type == 'generated' and compute is not None:
        raise ValueError('This generated-design route does not provide comparable measured GPU seconds; use the native design-count budget.')
    limits = raw.get("generator_limits", {})
    if not isinstance(limits, dict) or set(limits) - set(branches):
        raise ValueError("Shared generator_limits may only name selected generator branches.")

    acceptance_node = raw.get("acceptance_node")
    if acceptance_node is not None:
        if objective_type != "accepted":
            raise ValueError("acceptance_node is only a stopping source for a passing-count objective.")
        if acceptance_node not in nodes or nodes[acceptance_node]["data"]["kind"] != "shared_filter":
            raise ValueError("Select an existing Validation & Acceptance / Shared scientific filters node.")
        from mn_molecular_design_studio.validation_acceptance import campaign_policy_from_node
        resolved_target_type = resolve_pipeline_target_type(nodes, incoming, acceptance_node)
        resolved_binder_format = resolve_pipeline_binder_format(nodes, incoming, acceptance_node)
        policy = campaign_policy_from_node(
            nodes[acceptance_node]["data"]["params"], target_type=resolved_target_type,
            binder_format=resolved_binder_format,
            source_tools=pipeline_filter_source_tools(nodes, incoming, acceptance_node),
        )
        ancestors, pending = set(), list(incoming[acceptance_node])
        while pending:
            value = pending.pop()
            if value not in ancestors:
                ancestors.add(value)
                pending.extend(incoming[value])
        if not set(branches) <= ancestors:
            raise ValueError("The acceptance node must receive the selected generator branches.")
        stages = copy.deepcopy(raw.get("validation_stages") or [])
        if len(stages) != 1 or stages[0].get("workflow") != "refolding.optimized_prediction":
            raise ValueError("A node-bound acceptance objective requires one configured independent prediction stage.")
        stages[0].update(acceptance_policy=policy, acceptance_node=acceptance_node,
                         required_metrics=[], rules=[])
        raw["validation_stages"] = stages

    common_target = None
    branch_configs = []
    planned_designs = 0
    planned_branch_targets = 0
    for node_id in branches:
        node = nodes[node_id]
        kind = node["data"]["kind"]
        route = workflow_capability(kind)
        if (NODE_CATALOG[kind]['category'] not in {'Design engine', 'Design pipeline'}
                or not route.get('modular_source') or not route.get('route_registered')
                or node["data"].get("enabled") is False or node["data"].get("retained_run_dir")):
            raise ValueError(f"Campaign branch {node_id} must be an enabled fresh registered design workflow.")
        tool_id = route.get('tool')
        from mn_molecular_design_studio.engine.workflow_engine.workflows.generator_capabilities import generator_capabilities
        try:
            tool_campaign = generator_capabilities(tool_id)
        except ValueError:
            tool_campaign = None
        if objective_type in {'accepted', 'time'}:
            if tool_campaign is None or not tool_campaign.campaign_adapter:
                raise ValueError(f"{NODE_CATALOG[kind]['label']} can report generated designs but has no verified replenishing campaign adapter for passing-count or timed objectives.")
            for parameter, allowed_values in tool_campaign.graph_campaign_constraints:
                if node['data']['params'].get(parameter) not in allowed_values:
                    raise ValueError(f"{NODE_CATALOG[kind]['label']} campaign requires {parameter} in {', '.join(allowed_values)}.")
            for parameter in tool_campaign.graph_campaign_exclusions:
                if node['data']['params'].get(parameter):
                    raise ValueError(f"{NODE_CATALOG[kind]['label']} campaigns do not support {parameter}.")
        count_field = route.get('design_count_field')
        if not count_field:
            raise ValueError(f"{NODE_CATALOG[kind]['label']} has no registered native design-count control.")
        requested_designs = int(node['data']['params'].get(count_field, 1))
        if requested_designs < 1:
            raise ValueError(f"{NODE_CATALOG[kind]['label']} needs a positive native design count.")
        planned_designs += requested_designs
        ancestors, pending = set(), list(incoming[node_id])
        while pending:
            ancestor = pending.pop()
            if ancestor in ancestors:
                continue
            ancestors.add(ancestor)
            pending.extend(incoming[ancestor])
        targets = sorted(value for value in ancestors if nodes[value]["data"]["kind"] == "target")
        if len(targets) != 1:
            raise ValueError(f"Shared generator {node_id} must resolve from exactly one Target Structure node.")
        if common_target is None:
            common_target = targets[0]
        elif common_target != targets[0]:
            raise ValueError("Shared generator branches must use the same target structure and chain mapping.")

        branch_limits = limits.get(node_id, {})
        if not isinstance(branch_limits, dict) or set(branch_limits) - {"max_attempts", "max_concurrent_generation_jobs", "target_count"}:
            raise ValueError(f"generator_limits.{node_id} supports target_count, max_attempts and max_concurrent_generation_jobs only.")
        branch_attempts = branch_limits.get("max_attempts", raw["max_attempts"])
        branch_jobs = branch_limits.get("max_concurrent_generation_jobs", max_generation)
        branch_target = branch_limits.get(
            'target_count', min(requested_designs, target_count) if objective_type == 'generated' else target_count,
        )
        if type(branch_attempts) is not int or not 1 <= branch_attempts <= raw["max_attempts"]:
            raise ValueError(f"generator_limits.{node_id}.max_attempts must be within the shared attempt budget.")
        if type(branch_jobs) is not int or not 1 <= branch_jobs <= max_generation:
            raise ValueError(f"generator_limits.{node_id}.max_concurrent_generation_jobs must fit within shared generation concurrency.")
        if objective_type != 'time' and (type(branch_target) is not int or not 1 <= branch_target <= target_count or branch_target > branch_attempts):
            raise ValueError(f"generator_limits.{node_id}.target_count must be within the shared target and branch attempt budget.")
        if objective_type == 'generated' and branch_target > requested_designs:
            raise ValueError(f"generator_limits.{node_id}.target_count cannot exceed that native workflow's requested design count.")
        planned_branch_targets += branch_target or 0
        if objective_type == 'generated' and not (tool_campaign and tool_campaign.campaign_adapter) and requested_designs > branch_attempts:
            raise ValueError(f"{NODE_CATALOG[kind]['label']} native design count exceeds its branch generation budget.")

        existing = node["data"]["params"].get("distributed_campaign") or {}
        existing_stages = existing.get("validation_stages") if isinstance(existing, dict) else None
        stages = raw.get("validation_stages")
        if objective_type == 'accepted' and existing_stages and existing_stages != stages:
            raise ValueError(f"Generator {node_id} has downstream criteria that differ from the shared scientific acceptance criteria.")
        if objective_type == 'accepted':
            from mn_molecular_design_studio.engine.workflow_engine.workflows.distributed_campaign import validate_campaign_config
            validated = validate_campaign_config({
                **{key: value for key, value in existing.items() if key in {
                    "seed", "batch_size", "max_concurrent_batches", "max_retries", "poll_interval_seconds",
                    "workstation_selection", "gpu_selection", "resources", "max_concurrent_validations",
                }},
                "enabled": True, "generator_id": tool_id,
                "objective_type": "accepted", "unique_accepted": True,
                "acceptance_level": "validated",
                "accepted_target": branch_target,
                "max_attempts": branch_attempts,
                "max_concurrent_generation_jobs": min(max_generation, branch_jobs),
                "max_concurrent_validations": max_validations,
                "workstation_selection": workstation_selection,
                "validation_stages": stages,
            })
            branch_configs.append((node_id, validated))
    if objective_type == 'generated' and planned_designs > raw['max_attempts']:
        raise ValueError('The sum of selected native design counts exceeds the shared generated-design budget.')
    if objective_type == 'generated' and target_count > planned_branch_targets:
        raise ValueError('The shared generated-design target exceeds the sum of selected per-branch design targets.')
    normalized_stages = branch_configs[0][1]["validation_stages"] if branch_configs else []
    if any(config["validation_stages"] != normalized_stages for _node_id, config in branch_configs[1:]):
        raise ValueError("Shared generators must use the same downstream predictor and configured metric meanings.")
    if raw.get("target_node") is not None and raw.get("target_node") != common_target:
        raise ValueError("The shared target mapping changed after this objective was configured.")
    # Keep only explicit branch overrides in the saved graph. Filling every
    # branch with the current shared defaults makes the UI mistake those
    # defaults for user overrides when the global limits are edited later.
    normalized_limits = {
        node_id: copy.deepcopy(limits[node_id])
        for node_id in branches if limits.get(node_id)
    }
    return {
        "enabled": True,
        "generator_nodes": list(branches),
        "target_node": common_target,
        "objective_type": objective_type,
        "unique_accepted": unique_accepted,
        "accepted_target": target_count if objective_type == 'accepted' else None,
        "generated_target": target_count if objective_type == 'generated' else None,
        "max_attempts": raw["max_attempts"],
        "max_concurrent_jobs": max_jobs,
        "max_concurrent_generation_jobs": max_generation,
        "max_concurrent_validations": max_validations,
        "workstation_selection": workstation_selection,
        "generator_limits": normalized_limits,
        **({"acceptance_node": acceptance_node} if acceptance_node is not None else {}),
        "validation_stages": normalized_stages if objective_type == 'accepted' else [],
        **{key: raw[key] for key in ("max_runtime_seconds", "deadline_at") if raw.get(key) is not None},
        **({"max_compute_seconds": float(compute)} if compute is not None else {}),
    }


def _compile_campaign_stop(graph: dict, nodes: dict, incoming: dict, *, allow_unresolved=False) -> dict[str, dict]:
    """Compile visible stop controls onto each existing native campaign adapter.

    The stop node is a graph-level configuration surface, not a second
    scheduler. The upstream shared-filter policy is copied unchanged into the
    registered generator campaign adapter, which owns dispatch, receipts,
    recovery, stopping and accepted-artifact collection.
    """
    stop_nodes = [node_id for node_id, node in nodes.items()
                  if node["data"]["kind"] == "campaign_stop"]
    if not stop_nodes:
        return {}
    if graph.get("shared_campaign"):
        raise ValueError("Use either Campaign Stop nodes or the Shared campaign panel for this graph, not both.")
    if len(stop_nodes) > 1:
        raise ValueError("Add one Campaign Stop node per graph campaign. Separate native campaign runs can use separate pipeline graphs.")

    from mn_molecular_design_studio.validation_acceptance import campaign_policy_from_node
    from mn_molecular_design_studio.engine.workflow_engine.workflows.distributed_campaign import validate_campaign_config
    from mn_molecular_design_studio.engine.workflow_engine.workflows.generator_capabilities import generator_capabilities

    stop_id = stop_nodes[0]
    parents = incoming[stop_id]
    if len(parents) != 1 or nodes[parents[0]]["data"]["kind"] != "shared_filter":
        raise ValueError("Connect Campaign Stop directly after a Shared scientific filters node.")
    filter_id = parents[0]
    pending, ancestors = list(incoming[filter_id]), set()
    while pending:
        ancestor = pending.pop()
        if ancestor in ancestors:
            continue
        ancestors.add(ancestor)
        pending.extend(incoming[ancestor])

    design_ancestors = [ancestor for ancestor in ancestors
                        if NODE_CATALOG[nodes[ancestor]["data"]["kind"]]["category"] in {"Design engine", "Design pipeline"}]
    eligible = []
    for ancestor in design_ancestors:
        kind = nodes[ancestor]["data"]["kind"]
        route = workflow_capability(kind)
        if not route.get("route_registered") or not route.get("tool"):
            continue
        try:
            capability = generator_capabilities(route["tool"])
        except ValueError:
            continue
        if capability.campaign_adapter and "validated" in capability.supported_stopping_policies:
            eligible.append((ancestor, kind, route, capability))
    if len(eligible) != 1 or len(design_ancestors) != 1:
        raise ValueError("Campaign Stop needs exactly one upstream design workflow with a verified validated-count campaign adapter.")

    generator_id, kind, route, capability = eligible[0]
    params = nodes[stop_id]["data"]["params"]
    generator = nodes[generator_id]["data"]["params"]
    if params["designs_per_job"] > params["max_design_attempts"]:
        raise ValueError("Designs per native job cannot exceed the campaign design-attempt cap.")
    resolved_target_type = resolve_pipeline_target_type(nodes, incoming, filter_id)
    resolved_binder_format = resolve_pipeline_binder_format(nodes, incoming, filter_id)
    if resolved_target_type not in {"structured", "fasta_idr"} and allow_unresolved:
        # Reusable starter graphs intentionally have no target yet. Keep Auto
        # unresolved in an editable draft; runnable validation resolves it
        # after the connected target and generator conditions are configured.
        return {}
    policy = campaign_policy_from_node(
        nodes[filter_id]["data"]["params"], target_type=resolved_target_type,
        binder_format=resolved_binder_format,
        source_tools=[route["tool"]],
    )
    analysis_nodes = [ancestor for ancestor in ancestors
                      if nodes[ancestor]["data"]["kind"] == "ipsae"]
    if analysis_nodes:
        # The current native controller can filter generator evidence directly;
        # its ipSAE stage requires an independent refolding stage first. Do not
        # silently compile away a visible analysis node and count/promote early.
        raise ValueError(
            "Campaign Stop cannot count the upstream ipSAE & Structure Analysis step on this native-evidence route. "
            "Analyze the saved candidate collection without Campaign Stop, or configure a supported independent-refolding campaign. "
            "The analysis node must not be skipped when deciding campaign acceptance."
        )
    runtime_hours = float(params["max_runtime_hours"])
    deadline = str(params.get("deadline_at") or "").strip()
    if runtime_hours < 0:
        raise ValueError("Maximum runtime hours cannot be negative.")
    campaign = copy.deepcopy(generator.get("distributed_campaign") or {})
    campaign.update({
        "enabled": True,
        "generator_id": route["tool"],
        "objective_type": "accepted",
        "acceptance_level": "validated",
        "unique_accepted": params["unique_accepted"],
        "accepted_target": params["passing_design_target"],
        "max_attempts": params["max_design_attempts"],
        "native_designs_per_job": params["designs_per_job"],
        "max_concurrent_generation_jobs": params["max_concurrent_generation_jobs"],
        "max_concurrent_validations": params["max_concurrent_validations"],
        "workstation_selection": params["workstation_selection"],
        "gpu_selection": params["gpu_selection"],
        "validation_stages": [{"workflow": "analysis.validation_acceptance", "acceptance_policy": policy}],
        "remote_artifact_policy": "eager" if params["unique_accepted"] else "auto",
        "seed": int(generator.get("seed") or campaign.get("seed") or 0),
    })
    if runtime_hours > 0:
        campaign["max_runtime_seconds"] = int(round(runtime_hours * 3600))
    else:
        campaign.pop("max_runtime_seconds", None)
    if deadline:
        from mn_molecular_design_studio.campaign_objectives import timestamp
        campaign["deadline_at"] = timestamp(deadline).isoformat()
    else:
        campaign.pop("deadline_at", None)
    campaign.setdefault("batch_size", 1)
    campaign.setdefault("max_concurrent_batches", 1)
    campaign.setdefault("max_retries", 1)
    campaign.setdefault("poll_interval_seconds", 2.0)
    resources = copy.deepcopy(campaign.get("resources") or {})
    resources["cpu_cores"] = params["cpu_cores_per_job"]
    if capability.minimum_vram_gb is not None:
        resources["min_vram_gb"] = max(float(resources.get("min_vram_gb", 0)), capability.minimum_vram_gb)
    campaign["resources"] = resources
    campaign = validate_campaign_config(campaign)
    generator["distributed_campaign"] = campaign
    return {stop_id: {"generator_node": generator_id, "generator_tool": route["tool"],
                      "campaign": copy.deepcopy(campaign), "filter_node": filter_id}}


def execution_options(request):
    reuse = request.get("reuse_completed", True)
    device = str(request.get("gpu_device") or "auto")
    if type(reuse) is not bool:
        raise ValueError("reuse_completed must be true or false.")
    if device not in {"auto", "all", "0", "1"}:
        raise ValueError("Choose automatic GPU assignment, all GPUs, GPU 0, or GPU 1.")
    return reuse, device


class PipelineInputError(ValueError):
    """A pipeline step needs input before the graph can be submitted."""

    def __init__(self, node_id, message):
        super().__init__(message)
        self.node_id = node_id


@dataclass(frozen=True)
class PipelineIssue:
    node_id: str | None
    message: str
    action: str = "configure"
    invalid: bool = False
    unfinished: bool = False


def inspect_graph(graph):
    """Return a draft plan and diagnostics. Submission still requires strict validation."""
    problems = []
    try:
        plan = _validate_graph(graph, require_inputs=True, require_files=False, problems=problems)
    except ValueError as exc:
        problems.append(PipelineIssue(getattr(exc, "node_id", None), str(exc), invalid=True))
        plan = None
    return plan, list(dict.fromkeys(problems))


def consumer_kinds(graph, source_id):
    """Direct enabled consumers of a source, for input pickers and validation."""
    downstream = {edge["target"] for edge in graph["edges"] if edge["source"] == source_id}
    return {n["data"]["kind"] for n in graph["nodes"]
            if n["id"] in downstream and n["data"].get("enabled", True)}


def accepts_trajectory_batch(graph, source_id):
    return consumer_kinds(graph, source_id) <= {"md_analysis", "results"}


def validate_graph(graph: dict, *, require_inputs=False, require_files=True, allow_incomplete=False, execution_graph=False) -> dict:
    return _validate_graph(graph, require_inputs=require_inputs, require_files=require_files,
                           allow_incomplete=allow_incomplete, execution_graph=execution_graph)


def _validate_graph(graph, *, require_inputs, require_files, allow_incomplete=False, execution_graph=False, problems=None):
    def report(issue):
        if problems is None:
            raise ValueError(issue.message)
        problems.append(issue)

    allow_incomplete = allow_incomplete and not require_inputs
    graph = clean_graph(migrate_template_graph(graph), execution_graph=execution_graph)
    from mn_molecular_design_studio.grouped_dataset_inputs import graph_inputs
    grouped = graph_inputs(graph, runnable=require_inputs)
    grouped_target = grouped[1]["id"] if grouped and grouped[1] else None
    nodes = {n["id"]: n for n in graph["nodes"]}
    if len(nodes) != len(graph["nodes"]):
        raise ValueError("Node IDs must be unique.")
    if not nodes and not allow_incomplete:
        raise ValueError("Add at least one input and a Results node.")
    incoming = {n: [] for n in nodes}
    outgoing = {n: [] for n in nodes}
    incoming_edges = {n: [] for n in nodes}
    outgoing_edges = {n: [] for n in nodes}
    edge_ids = set()
    for edge in graph["edges"]:
        source, target = edge.get("source"), edge.get("target")
        if source not in nodes or target not in nodes or source == target:
            raise ValueError("Connections must join two different existing nodes.")
        if not edge.get("id") or edge["id"] in edge_ids:
            raise ValueError("Connection IDs must be unique.")
        edge_ids.add(edge["id"])
        a, b = (NODE_CATALOG[nodes[i]["data"]["kind"]] for i in (source, target))
        source_handle = edge.get("sourceHandle", "out")
        target_handle = edge.get("targetHandle", "in")
        if edge.get("loop_back") is True and (a["key"], source_handle, b["key"], target_handle) != SCREENING_FEEDBACK:
            raise ValueError("Only next-batch selection can return compounds to docking.")
        compatibility = connection_compatibility(
            nodes[source]["data"]["kind"], nodes[target]["data"]["kind"],
            source_handle=source_handle, target_handle=target_handle,
        )
        if not compatibility["compatible"]:
            if problems is None:
                raise ValueError(compatibility["reason"])
            problems.append(PipelineIssue(target, compatibility["reason"], "connections", invalid=True))
            continue
        if edge.get("loop_back") is True:
            continue
        incoming[target].append(source)
        outgoing[source].append(target)
        incoming_edges[target].append(edge)
        outgoing_edges[source].append(edge)
        input_port = next(port for port in b["inputs"] if port.get("id", "in") == target_handle)
        if sum(1 for item in incoming_edges[target] if item.get("targetHandle", "in") == target_handle) > 1 and not input_port.get("multiple"):
            report(PipelineIssue(target, f"{b['label']} accepts one upstream connection on {input_port['label']}. Branch after its output instead.",
                                 "connections", invalid=True))
    if not allow_incomplete and is_screening_graph(graph):
        if issues := screening_graph_issues(graph):
            report(PipelineIssue(None, "Restore the screening recipe connections. " + " ".join(issues), "connections"))
        if all(node["data"]["kind"] in SCREENING_STAGES for node in nodes.values()):
            graph.update(template_id="unidock_active_learning", template_version=ACTIVE_LEARNING_TEMPLATE_VERSION)
        else:
            graph.pop("template_id", None)
            graph.pop("template_version", None)
    queue = sorted(n for n in nodes if not incoming[n])
    order, degrees = [], {n: len(incoming[n]) for n in nodes}
    while queue:
        node_id = queue.pop(0); order.append(node_id)
        for dest in outgoing[node_id]:
            degrees[dest] -= 1
            if degrees[dest] == 0:
                queue.append(dest)
    if len(order) != len(nodes):
        raise ValueError("A pipeline cannot contain a cycle. Connect steps in the order data should flow.")
    for node_id, node in nodes.items():
        if node["data"]["kind"] not in {"shared_filter", "complex_analysis"}:
            continue
        if allow_incomplete and not incoming[node_id]:
            continue
        if len(incoming[node_id]) != 1:
            report(PipelineIssue(node_id, "Scientific filters and Complex Analysis need one connected CandidateSet input.", "connections"))
            continue
        pending, ancestors = list(incoming[node_id]), set()
        while pending:
            ancestor = pending.pop()
            if ancestor in ancestors:
                continue
            ancestors.add(ancestor)
            pending.extend(incoming[ancestor])
        collection_kinds = {"candidate_merge", "run_source", "design_source", "generation_source",
                            "backbone_source", "project_design_source", "molecule_source"}
        if not any(nodes[ancestor]["data"]["kind"] in collection_kinds for ancestor in ancestors):
            report(PipelineIssue(node_id, "Connect a Candidate collection or saved Run source before Shared scientific filters so every candidate has a validated identity and provenance.", "connections"))
    output_types = {}
    output_formats = {}
    ligand_context = {}
    cofold_task_context = {}
    cofold_source_context = {}
    from mn_molecular_design_studio.candidate_sets import KINDS, validate_settings

    def validate_options_for_step(node_id, kind):
        if kind in KINDS:
            validate_settings(kind, nodes[node_id]["data"]["params"])
        if kind == "ligand_pose_assessment":
            from mn_molecular_design_studio.engine.workflow_engine.workflows.ligand_pose_assessment import validate_options
            validate_options(nodes[node_id]["data"]["params"])
        if kind == "filter":
            from mn_molecular_design_studio.candidate_selection import selection_policy
            selection_policy(nodes[node_id]["data"]["params"])

    for node_id in order:
        kind = nodes[node_id]["data"]["kind"]
        spec = NODE_CATALOG[kind]
        try:
            validate_options_for_step(node_id, kind)
        except ValueError as exc:
            if problems is None:
                raise
            problems.append(PipelineIssue(node_id, str(exc), invalid=True))
        inherited_tasks = {cofold_task_context[source] for source in incoming[node_id] if source in cofold_task_context}
        inherited_sources = {cofold_source_context[source] for source in incoming[node_id] if source in cofold_source_context}
        cofold_task_context[node_id] = (
            nodes[node_id]["data"]["params"].get("task_type") if kind == "cofold_input"
            else next(iter(inherited_tasks)) if len(inherited_tasks) == 1
            else None
        )
        cofold_source_context[node_id] = (
            node_id if kind == 'cofold_input'
            else next(iter(inherited_sources)) if len(inherited_sources) == 1
            else None
        )
        ligand_context[node_id] = (nodes[node_id]['data']['params'].get('pipeline_task') in {'ligand_binder','motif_ligand'}
                                   if kind == 'complexa_generator'
                                   else any(ligand_context[source] for source in incoming[node_id]))
        if kind == 'af2' and ligand_context[node_id]:
            report(PipelineIssue(node_id, 'AlphaFold2 does not predict ligand complexes. Use RosettaFold3, or ESMFold for the binder alone.', "connections", invalid=True))
        inherited_types = set()
        for edge in incoming_edges[node_id]:
            source = edge["source"]
            if (nodes[source]["data"]["kind"] == "run_source"
                    and nodes[source]["data"]["params"].get("selected_docking_poses") is not None):
                from mn_molecular_design_studio.run_graph import compatible_docking_pose_analysis
                if not compatible_docking_pose_analysis(kind):
                    report(PipelineIssue(node_id, "Explicit docking-pose selections connect only to registered protein–ligand analysis tools such as PLIP.", "connections", invalid=True))
            input_port = next(port for port in spec["inputs"] if port.get("id", "in") == edge.get("targetHandle", "in"))
            # A node can publish different artifacts on different sockets.
            # Filters preserve their input type across their output branches.
            source_kind = nodes[source]["data"]["kind"]
            if source_kind == "filter":
                upstream_type = output_types[source]
            else:
                upstream_type = next(port["type"] for port in NODE_CATALOG[source_kind]["outputs"]
                                     if port["id"] == edge.get("sourceHandle", "out"))
            inherited_types.add(upstream_type)
            if upstream_type != "candidates" and upstream_type not in input_port.get("accepts", []):
                report(PipelineIssue(node_id, f"{nodes[source]['data']['label']} does not supply {upstream_type} artifacts required by {input_port['label']} on {spec['label']}.", "connections", invalid=True))
        if kind in {"ligandmpnn", "foundry_mpnn", "abmpnn"} and "target" in inherited_types and len(incoming[node_id]) != 1:
            message = "Connect a single structure or one or more candidate collections."
            if problems is None:
                raise PipelineInputError(node_id, message)
            problems.append(PipelineIssue(node_id, message, "connections", invalid=True))
        output_types[node_id] = (next(iter(inherited_types)) if kind == "filter" and len(inherited_types) == 1
                                 else "candidates" if kind == "filter" and inherited_types
                                 else spec["outputs"][0]["type"] if spec["outputs"] else "results")
        output_formats[node_id] = output_formats[incoming[node_id][0]] if kind == "filter" and incoming[node_id] else spec["formats"]
    from mn_molecular_design_studio.candidate_execution import node_policy, supports, workstation_batch_plan
    executions = {node_id: node_policy(graph, node["data"]) for node_id, node in nodes.items()}
    if require_inputs and graph.get("candidate_execution", {}).get("workstation_batches"):
        inheriting = [node_id for node_id, node in nodes.items()
                      if node["data"].get("enabled", True) and not node["data"].get("execution")
                      and executions[node_id].get("workstation_batches")]
        if len(inheriting) != 1:
            raise ValueError("Initial workstation batch counts in Pipeline settings need exactly one enabled generator using those settings.")
    contact_inputs = set()
    if require_inputs and any(n["data"]["kind"] in {"docked_pose_source", "tile_hybrid_pose_assessment",
                                                   "ligand_pose_consensus"} for n in nodes.values()):
        from .connected_ligand_screen import required_contact_inputs

        contact_inputs = required_contact_inputs(graph)

    def validate_step(node_id, node):
        kind = node["data"]["kind"]
        execution = executions[node_id]
        if (execution["mode"] == "sharded" and "execution" in node["data"]
                and not supports(kind, {"candidates_jsonl": "preflight"}) and kind not in KINDS
                and kind not in {"target", "binder_context", "results"}):
            raise ValueError(f"{node['data']['label']} has no collection-sharding adapter; use native execution.")
        if node["data"].get("enabled") is False:
            return
        if kind == "ligand_pose_consensus" and not allow_incomplete:
            screening_panel.validate_inputs(nodes, incoming_edges, node_id)
        if execution.get("workstation_batches"):
            from mn_molecular_design_studio.workflow_modes import capability

            route = capability(kind)
            params = node["data"]["params"]
            if not route.get("generator_only") or params.get("distributed_campaign") or graph.get("shared_campaign", {}).get("enabled"):
                raise PipelineInputError(node_id, "Set workstation batch counts on a partitionable generator step without a separate campaign objective.")
            try:
                workstation_batch_plan(execution, params[route.get("design_count_field") or "num_designs"])
            except ValueError as exc:
                raise PipelineInputError(node_id, str(exc)) from exc
        for input_port in NODE_CATALOG[kind]["inputs"]:
            if kind not in SCREENING_STAGES and not allow_incomplete and not input_port.get("optional") and not any(edge.get("targetHandle", "in") == input_port.get("id", "in") for edge in incoming_edges[node_id]):
                report(PipelineIssue(node_id, f"Connect {input_port.get('label', 'an input')} to {node['data']['label']}.", "connections", unfinished=True))
        if not allow_incomplete and kind not in {"results", "active_results"} and not any(e["source"] == node_id for e in graph["edges"]):
            report(PipelineIssue(node_id, f"Connect {node['data']['label']} to a downstream step or Results node.", "connections", unfinished=True))
        if kind == "target":
            params = node["data"]["params"]
            if params.get("target_input") == "idr":
                if any(nodes[dest]["data"]["kind"] not in SEQUENCE_TARGET_STEPS for dest in outgoing[node_id]):
                    raise PipelineInputError(node_id, "Connect this sequence target directly to an IDR-compatible design step.")
                if require_inputs and not (params.get("target_pdb") and params.get("target_sequence")):
                    raise PipelineInputError(node_id, "Enter the IDR sequence in the Target step.")
            elif require_inputs and node_id != grouped_target and not params.get("target_pdb"):
                raise PipelineInputError(node_id, "Load a target structure before running the pipeline.")
        if require_inputs and kind in {"sequence_set_input", "structure_set_input"}:
            from mn_molecular_design_studio.pipeline_molecule_inputs import sequence_collection, structure_collection

            params = node["data"]["params"]
            try:
                if kind == "sequence_set_input":
                    sequence_collection(params["sequences"])
                else:
                    structure_collection(params["structure_paths"], require_files=require_files)
            except ValueError as exc:
                raise PipelineInputError(node_id, str(exc)) from exc
        if require_inputs and kind == "compound_set_input":
            from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
            from mn_molecular_design_studio.ligand_compounds import load_compound_set

            value = node["data"]["params"]["compound_set_file"]
            path = resolve_stored_path(value, must_exist=True) if value and require_files else None
            if not value or require_files and (path is None or not path.is_file()):
                raise PipelineInputError(node_id, "Choose an available compound set.")
            if path:
                load_compound_set(path)
        if require_inputs and kind == "ligand_sdf_input":
            from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
            ligand = node["data"]["params"].get("ligand_sdf")
            path = resolve_stored_path(ligand, must_exist=True) if require_files and ligand else None
            if not ligand or (require_files and (path is None or not path.is_file())):
                raise PipelineInputError(node_id, "Choose an available ligand SDF file.")
        if require_inputs and kind == "md_source":
            from mn_molecular_design_studio.md_pipeline import source_selections, source_workstation

            selections = source_selections(node["data"]["params"])
            if not selections:
                raise PipelineInputError(node_id, "Choose a completed MD job, recorded segment and matching topology in Saved MD run.")
            if len(selections) > 1:
                # Remote-only preflight cannot reinterpret portable inputs on
                # the requesting workstation. The cluster assigns the graph to
                # the named owner before its local file verification.
                named = {source_workstation(item["source_run_dir"]) for item in selections if
                         require_files or item["source_run_dir"].startswith("cluster://")}
                if len(named) > 1:
                    raise PipelineInputError(node_id, "Choose trajectories on one workstation for this pipeline.")
                if not accepts_trajectory_batch(graph, node_id):
                    raise PipelineInputError(node_id, "Connect multiple trajectories to MD Analysis or Results. Other MD steps require one trajectory.")
        if kind in tile_workflows.TILES:
            linked = {edge.get("targetHandle", "in"): edge["source"] for edge in incoming_edges[node_id]}
            if node_id in contact_inputs and not node["data"]["params"]["workflow_parameters"].get("contact_residue"):
                raise PipelineInputError(node_id, "Set the contact residue in author numbering (chain:number:name).")
            from .screening_md import pose_preparation, validate_selection
            if kind == "tile_complex_prepare" and "target" in linked and not allow_incomplete:
                parent_kind = nodes[linked["target"]]["data"]["kind"]
                if parent_kind == "filter":
                    validate_selection(nodes, incoming_edges, node_id)
                elif NODE_CATALOG[parent_kind]["outputs"][0]["type"] == "candidates":
                    raise PipelineInputError(node_id, "Connect a structure or a single filtered reference pose.")
            pose_input = (kind in OPENMM_MD_NODES or kind == "tile_md_gromacs") and pose_preparation(graph, linked.get("complex"))
            if pose_input and {"ligand", "amber_system"} & linked.keys():
                raise PipelineInputError(node_id, "The selected pose supplies its matching ligand. Disconnect the separate ligand or Amber system.")
            amber_preparation = None
            if kind in OPENMM_MD_NODES and "amber_system" in linked:
                amber_preparation = nodes[linked["amber_system"]]["data"]["params"]["workflow_parameters"]
            try:
                tile_workflows.validate_parameters(
                    tile_workflows.TILES[kind], node["data"]["params"]["workflow_parameters"],
                    set(linked), runnable=require_inputs, amber_preparation=amber_preparation,
                    pose_input=pose_input,
                    design_mode=node["data"]["params"].get("ligand_design_mode", ""),
                )
            except ValueError as exc:
                raise PipelineInputError(node_id, str(exc)) from exc
        if kind == "md_analysis":
            from mn_molecular_design_studio.md_pipeline import validate_analysis_parameters
            validate_analysis_parameters(node["data"]["params"])
        if require_inputs and kind == "results" and node["data"]["params"].get("attach_surface_predictions"):
            surface_steps = [source for source in incoming[node_id] if nodes[source]["data"]["kind"] == "surface_analysis"
                             or nodes[source]["data"]["kind"].startswith("tile_detection_")]
            if not surface_steps:
                raise PipelineInputError(node_id, "Connect a surface prediction to these Results to attach it to a Dataset.")
            for step in surface_steps:
                if not any(nodes[source]["data"]["kind"] == "target"
                           and (source == grouped_target or
                                (nodes[source]["data"]["params"].get("target_source_structure_id")
                                 and nodes[source]["data"]["params"].get("target_source_molecule_id")))
                           for source in incoming[step]):
                    raise PipelineInputError(node_id, "Connect a Target with a structure selected from Datasets to each surface prediction.")
        if require_inputs and kind == "results" and node["data"]["params"].get("publish_benchmark_refolds"):
            from mn_molecular_design_studio.benchmark_refolds import BENCHMARK_INPUTS, BENCHMARK_SELECTION_INPUTS

            connected = {nodes[source]["data"]["kind"]: source for source in incoming[node_id]}
            if set(connected) not in (set(BENCHMARK_INPUTS), set(BENCHMARK_SELECTION_INPUTS)) or len(incoming[node_id]) != len(BENCHMARK_INPUTS):
                raise PipelineInputError(node_id, "Connect the original Database selection, Select best refold, ipSAE and Rosetta to these benchmark Results.")
            cohort = connected["molecule_source"]
            selection = connected.get("refold_select")
            if selection:
                upstream = incoming[selection]
                if len(upstream) != 1 or nodes[upstream[0]]["data"]["kind"] != "prediction_af3_cuda":
                    raise PipelineInputError(selection, "Connect the benchmark AF3 CUDA step to Select best refold.")
                refold = upstream[0]
            else:
                refold = connected["prediction_af3_cuda"]
            if (not any(edge["source"] == cohort and edge["targetHandle"] == "in" for edge in incoming_edges[refold])
                    or set(incoming[connected["ipsae"]]) != {cohort, selection or refold}
                    or incoming[connected["rosetta_metrics"]] != [selection or refold]):
                raise PipelineInputError(node_id, "Connect the original Database selection to ipSAE and send the same refold output to both ipSAE and Rosetta.")
        if kind in TEMPLATE_IDR_STEPS:
            from mn_molecular_design_studio import kejia_idr_input, peptide_trap_input

            target = nodes[incoming[node_id][0]]["data"]["params"] if incoming[node_id] else {}
            if incoming[node_id] and target.get("target_input") != "idr":
                raise PipelineInputError(node_id, "Connect a Target step that supplies an IDR sequence.")
            if require_inputs and not node["data"].get("retained_run_dir"):
                adapter = kejia_idr_input if kind == "kejia_idr" else peptide_trap_input
                try:
                    adapter.prepare_request(sequence_template_parameters(node["data"]["params"], target),
                                            require_files=require_files)
                except ValueError as exc:
                    raise PipelineInputError(node_id, str(exc)) from exc
        if require_inputs and kind == "active_library":
            seed = next((n for n in nodes.values() if n["data"]["kind"] == "active_seed"), None)
            if seed is not None:
                check_library = validate_active_library_sources if require_files else _validate_active_library_selection
                try:
                    if not incoming[node_id] and not incoming[seed["id"]]:
                        check_library(node["data"]["params"], seed["data"]["params"])
                    elif not incoming[node_id] and not all(node["data"]["params"].get(key) for key in ("library_id", "feature_manifest")):
                        raise ValueError("Choose a registered fingerprint library or connect the fingerprint manifest.")
                    elif not incoming[seed["id"]] and not all(seed["data"]["params"].get(key) for key in ("library_id", "centroid_manifest")):
                        raise ValueError("Choose a registered centroid library or connect the centroid manifest.")
                except ValueError as exc:
                    seed_params = seed["data"]["params"]
                    seed_missing = not seed_params.get("library_id") or not seed_params.get("centroid_manifest")
                    screening_params = node["data"]["params"]
                    screening_ready = screening_params.get("library_id") and screening_params.get("feature_manifest")
                    raise PipelineInputError(seed["id"] if screening_ready and seed_missing else node_id, str(exc)) from exc
        if require_inputs and kind == "active_target":
            target_path = str(node["data"]["params"].get("target_pdb") or "").strip()
            if not target_path or (require_files and not Path(target_path).expanduser().is_file()):
                raise PipelineInputError(node_id, "Choose an existing imported receptor structure.")
            if any(nodes[dest]["data"]["kind"] == "active_docking" and
                   nodes[dest]["data"]["params"]["docking_mode"] in {"hybrid", "ligand_based"}
                   for dest in outgoing[node_id]):
                target = node["data"]["params"]
                ligand = target.get("reference_ligand_sdf") or target.get("alignment_ligand_sdf")
                if not ligand or (require_files and not Path(ligand).expanduser().is_file()):
                    raise PipelineInputError(node_id, "Choose the reference ligand SDF for this docking mode.")
        if require_inputs and kind == "active_accumulate" and not node["data"]["params"]["retained_pose_count"]:
            if any(n["data"]["kind"] == "active_results" and outgoing[n["id"]] for n in nodes.values()):
                raise PipelineInputError(node_id, "Retain poses for the connected selection step.")
        if require_inputs and kind == 'cofold_input':
            params = node['data']['params']
            from mn_molecular_design_studio.pipeline_molecule_inputs import PROTEIN_PARTNER_TASKS, WIRED_FIELDS

            task = params.get('task_type')
            ports = {edge["targetHandle"] for edge in incoming_edges[node_id]}
            target_batch = "sequences" in ports or params.get("sequence_file")
            compound_batch = "compounds" in ports or params.get("compound_set_file")
            if "compounds" in ports and task != "protein_ligand":
                raise PipelineInputError(node_id, "Choose Protein–ligand complex to use the connected compounds.")
            if "partners" in ports and task not in PROTEIN_PARTNER_TASKS:
                raise PipelineInputError(node_id, "Choose a protein partner task to use the connected partner sequences.")
            if not (params.get('target_protein_sequences', '').strip() or target_batch or "target" in ports):
                raise PipelineInputError(node_id, 'Enter at least one target protein sequence in Molecular inputs.')
            target_count = len([part for part in re.split(r'[:\n\r]+', params.get('target_protein_sequences', '')) if part.strip()])
            partner_count = len([part for part in re.split(r'[:\n\r]+', params.get('partner_protein_sequences', '')) if part.strip()])
            if task == 'protein' and target_count != 1 and not target_batch and "target" not in ports:
                raise PipelineInputError(node_id, 'The protein monomer task accepts exactly one protein sequence.')
            if task in PROTEIN_PARTNER_TASKS and "partners" not in ports and not params.get('partner_protein_sequences', '').strip():
                raise PipelineInputError(node_id, 'Enter at least one partner protein sequence for this cofolding task.')
            if task == 'protein_macrocyclic' and "partners" not in ports and partner_count != 1:
                raise PipelineInputError(node_id, 'The protein–macrocyclic peptide task accepts exactly one cyclic partner sequence.')
            if task == 'protein_ligand' and not (compound_batch or params.get('ligand_ccd_codes', '').strip() or params.get('ligand_smiles', '').strip()):
                raise PipelineInputError(node_id, 'Enter a CCD code or SMILES string for the protein–ligand task.')
            ligand_format = params.get('ligand_input_type', 'smiles')
            if task == 'protein_ligand' and not compound_batch and ligand_format == 'ccd' and not params.get('ligand_ccd_codes', '').strip():
                raise PipelineInputError(node_id, 'Enter a CCD code for the selected ligand notation.')
            if task == 'protein_ligand' and not compound_batch and ligand_format == 'smiles' and not params.get('ligand_smiles', '').strip():
                raise PipelineInputError(node_id, 'Enter a SMILES string for the selected ligand notation.')
            if task == 'protein_dna' and not params.get('dna_sequences', '').strip():
                raise PipelineInputError(node_id, 'Enter a DNA sequence for the protein–DNA task.')
            if task == 'protein_rna' and not params.get('rna_sequences', '').strip():
                raise PipelineInputError(node_id, 'Enter an RNA sequence for the protein–RNA task.')
            if task == 'protein_macrocyclic' and not params.get('cyclic_partner'):
                raise PipelineInputError(node_id, 'Mark the protein partner as cyclic for the macrocyclic task.')
            if require_files:
                from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
                wired_fields = {field for port in ports for field in WIRED_FIELDS[port]}
                for field in ('compound_set_file', 'sequence_file', 'target_pdb'):
                    if field in wired_fields:
                        continue
                    value = str(params.get(field) or '').strip()
                    if not value:
                        continue
                    path = resolve_stored_path(value, must_exist=True)
                    if path is None or not path.is_file():
                        label = 'optional target PDB path' if field == 'target_pdb' else f'{field} collection'
                        raise PipelineInputError(node_id, f'The {label} in Molecular inputs does not exist.')
        if require_inputs and kind == "boltz2" and node["data"]["params"].get("predict_affinity"):
            source_id = cofold_source_context.get(node_id)
            if not source_id or cofold_task_context.get(node_id) != "protein_ligand":
                raise PipelineInputError(node_id, "Connect Molecular inputs set to Protein–ligand complex for Boltz-2 affinity.")
            source = nodes[source_id]["data"]["params"]
            if not source.get("compound_set_file") and not any(
                    edge["targetHandle"] == "compounds" for edge in incoming_edges[source_id]):
                if not source.get("compound_name", "").strip():
                    raise PipelineInputError(source_id, "Enter a compound name for the ligand in Molecular inputs.")
                try:
                    codes, smiles = _optimized_prediction._parse_ligands(source["ligand_ccd_codes"], source["ligand_smiles"])
                except ValueError as exc:
                    raise PipelineInputError(source_id, str(exc)) from exc
                if len(codes) + len(smiles) != 1:
                    raise PipelineInputError(source_id, "Enter one ligand for Boltz-2 affinity or choose a compound collection.")
        if require_inputs and NODE_CATALOG[kind].get('requires_target_structure'):
            if cofold_task_context.get(node_id):
                source_id = cofold_source_context.get(node_id)
                source_input = nodes[source_id]['data']['params'] if source_id in nodes else None
                if source_input is None:
                    raise PipelineInputError(node_id, "Connect a single Molecular inputs step with a fixed target structure.")
                ports = {edge["targetHandle"]: edge["source"] for edge in incoming_edges[source_id]}
                target_node = nodes[ports["target"]]["data"]["params"] if "target" in ports else source_input
                path = str((target_node or {}).get("target_pdb") or "").strip()
                if "sequences" in ports or source_input.get("sequence_file"):
                    raise PipelineInputError(source_id, f"{node['data']['label']} uses a fixed target structure. Connect a collection to Partner sequences.")
                if not path:
                    raise PipelineInputError(source_id, f"{node['data']['label']} requires a target structure in Molecular inputs.")
                if kind == 'af2' and Path(path).suffix.lower() != '.pdb':
                    raise ValueError('AlphaFold2 Initial Guess requires a PDB file (mmCIF is not supported by this input mode).')
        if (require_inputs or allow_incomplete) and cofold_task_context.get(node_id) and NODE_CATALOG[kind].get('molecule_tasks'):
            requested_task = cofold_task_context[node_id]
            if requested_task not in NODE_CATALOG[kind]['molecule_tasks']:
                raise ValueError(f"{node['data']['label']} does not support the selected {requested_task.replace('_', ' / ')} prediction task.")
            if requested_task == 'protein_ligand' and NODE_CATALOG[kind].get('ligand_input_formats'):
                source_id = cofold_source_context.get(node_id)
                inputs = nodes[source_id]["data"]["params"] if source_id in nodes else {}
                compound_set = inputs.get("compound_set_file") or any(
                    edge["targetHandle"] == "compounds" for edge in incoming_edges.get(source_id, ()))
                ligand_format = "smiles" if compound_set else inputs.get("ligand_input_type", "smiles")
                if ligand_format not in NODE_CATALOG[kind]['ligand_input_formats']:
                    raise ValueError(f"{node['data']['label']} does not accept {ligand_format.upper()} ligand inputs.")
        if require_inputs and kind == "complexa_generator" and not incoming[node_id] and not node["data"]["params"].get("target_pdb"):
            raise ValueError("Load a structure in Proteina-Complexa Generator or connect a Target block.")
        if require_inputs and kind in RFD4_DESIGN_NODES and not incoming[node_id]:
            params = node["data"]["params"]
            if params["task"] == "cyclic_peptide_binder":
                raise PipelineInputError(node_id, "Connect a Target step with the annotated cyclic complex.")
            needs_target = params["input_mode"] == "guided" and params["task"] not in {"rna_design", "unconditional", "score_structures", "existing_structure"}
            if needs_target and not params["target_structure"]:
                raise PipelineInputError(node_id, "Connect a Target step or supply an input structure for RFD4.")
        length = node["data"]["params"].get("binder_length")
        scaffold_mode = kind in {"bindcraft2", "bindcraft2_generator", "turbocraft2"} and node["data"]["params"].get("modality") in {"VHH", "scFv", "Fab", "ARP"}
        if isinstance(length, str) and not (length == "" and scaffold_mode):
            match = re.fullmatch(r"(\d+)(?:-(\d+))?", length)
            if not match or not 1 <= int(match[1]) <= int(match[2] or match[1]) <= 10000:
                raise ValueError("Binder length must be a positive length or range, such as 74 or 60-100.")
        if require_inputs and kind == "interaction_reference":
            selection = node["data"]["params"]
            if not (re.fullmatch(r"[a-zA-Z0-9_-]+", selection["analysis_run"])
                    and re.fullmatch(r"item_[0-9]+", selection["analysis_item"])
                    and re.fullmatch(r"[a-f0-9]{64}", selection["profile_digest"])):
                raise PipelineInputError(node_id, "Choose an analyzed ligand pose for the interaction reference.")
        if kind == "docked_pose_source":
            from mn_molecular_design_studio.docked_pose_shortlist import check_selection, normalize_contact_rules

            params = node["data"]["params"]
            try:
                saved = params["pose_input"] != screening_stages.SCORES
                if saved and incoming[node_id]:
                    raise ValueError("Disconnect the screen before choosing a saved pipeline stage.")
                if saved and require_inputs and not (params["source_job"] and params["source_step"]):
                    raise ValueError("Choose a completed pipeline and its saved output.")
                if any(e.get("sourceHandle") == "pose_evidence" for e in outgoing_edges[node_id]):
                    if params["pose_input"] != screening_stages.EVIDENCE and not allow_incomplete:
                        raise ValueError("Choose saved engine poses for the pose evidence connection.")
                if saved and params["pose_input"] != screening_stages.POSES and "docked_pose_assess" in consumer_kinds(graph, node_id):
                    raise ValueError("Choose selected poses or docking scores before running a new pose assessment.")
                check_selection(params["docking_sources"], require_cutoffs=require_inputs and not incoming[node_id] and not saved)
                if require_inputs and incoming[node_id] and params["connected_score_threshold"] is None:
                    raise ValueError("Set the score cutoff for the connected screen.")
                params["target_contacts"] = normalize_contact_rules(params["target_contacts"])
                if node_id in contact_inputs and not params["target_contacts"]:
                    raise ValueError("Add a primary contact under Interaction tools and contact rules for the H-bond filter.")
            except ValueError as exc:
                raise PipelineInputError(node_id, str(exc)) from exc
        if require_inputs and kind == "tile_hybrid_pose_assessment":
            from mn_molecular_design_studio.candidate_execution import node_policy

            if node_policy(graph, node["data"])["mode"] != "sharded":
                raise PipelineInputError(node_id, "Enable batches for worker-local docking and assessment.")
        if require_inputs and kind == "docked_pose_assess":
            from mn_molecular_design_studio.docked_pose_shortlist import assessment_tools

            params = node["data"]["params"]
            if params["contact_rule_method"] not in assessment_tools(params):
                raise PipelineInputError(node_id, "Enable the interaction method selected for contact filtering.")
        if require_inputs and kind == "docked_pose_rank":
            sources = {nodes[source]["data"]["kind"] for source in incoming[node_id]}
            method = node["data"]["params"]["contact_rule_method"]
            if "docked_pose_assess" in sources and len(sources) > 1:
                raise PipelineInputError(node_id, "Rank either worker-local pose assessments or separate analysis branches in one node.")
            if sources != {"docked_pose_assess"} and method not in sources:
                raise PipelineInputError(node_id, "Connect the chosen interaction analysis to Rank MD shortlist.")
        if require_inputs and kind == "run_source" and not str(node["data"]["params"].get("run_reference") or "").startswith("run:"):
            raise ValueError("Select a Run output from this project.")
        if require_inputs and kind == "design_source" and not node["data"]["params"].get("source_run_dir"):
            raise ValueError("Select a successful design job from this project.")
        if require_inputs and kind == "molecule_source" and not (node["data"]["params"].get("source_run_dir")
                                                                  or node["data"]["params"].get("grouped_inputs")):
            raise ValueError("Select molecules in Database and choose Use in pipeline.")
        if require_inputs and kind == "generation_source" and not node["data"]["params"].get("source_run_dir"):
            raise ValueError("Select a completed generator job from this project.")
        if require_inputs and kind == "project_design_source":
            if not node["data"]["params"].get("source_run_dir"):
                raise PipelineInputError(node_id, "Select a completed design job from this project.")
            if not node["data"]["params"].get("selected_candidate_ids"):
                raise PipelineInputError(node_id, "Select one or more design candidates from that job.")
        if require_inputs and kind=='backbone_source' and not node['data']['params'].get('source_run_dir'):
            raise ValueError('Select a completed generator job from this project.')
        if require_inputs and kind in {"sabr", "abmpnn"} and not incoming[node_id]:
            raise ValueError(f"Connect antibody designs to {NODE_CATALOG[kind]['label']}.")
        if require_inputs and kind == "abmpnn" and not any(node["data"]["params"].get(key) for key in ("redesign_cdr1", "redesign_cdr2", "redesign_cdr3")):
            raise ValueError("Select at least one CDR region for AbMPNN redesign.")
        if require_inputs and kind in generator_input.ENGINES and not incoming[node_id]:
            p=node['data']['params']
            if p.get('task') not in {'unconditional','symmetry','custom','fold'} and not p.get('target_pdb'):
                raise ValueError('Load a structure in '+node['data']['label']+' or connect a Target block.')
        if require_inputs and kind == "rfdiffusion_beta_pairing" and not node["data"].get("retained_run_dir"):
            p = node["data"]["params"]
            if not incoming[node_id] and not p.get("target_pdb"):
                raise ValueError("Load a PDB target in RFdiffusion β-pairing or connect a Target block.")
            if not str(p.get("target_beta_strands") or "").strip():
                raise ValueError("Select target β-strand residue ranges for RFdiffusion β-pairing.")
    for node_id, node in nodes.items():
        try:
            validate_step(node_id, node)
        except ValueError as exc:
            if problems is None:
                raise
            problems.append(PipelineIssue(getattr(exc, "node_id", node_id), str(exc),
                                          invalid=not isinstance(exc, PipelineInputError)))
    if not allow_incomplete and not any(n["data"]["kind"] in {"results", "active_results"} for n in nodes.values()):
        report(PipelineIssue(None, "Add a Results node to collect the pipeline outputs.", "connections", unfinished=True))
    shared_campaign = _validate_shared_campaign(graph, nodes, incoming) if not allow_incomplete else None
    if shared_campaign:
        graph["shared_campaign"] = shared_campaign
    campaign_stops = (_compile_campaign_stop(graph, nodes, incoming, allow_unresolved=not require_inputs)
                      if not allow_incomplete else {})
    return {"graph": graph, "order": order, "incoming": incoming, "outgoing": outgoing,
            "incoming_edges": incoming_edges, "outgoing_edges": outgoing_edges,
            "campaign_stops": campaign_stops}


def fingerprint(kind: str, params: dict, upstream: list[str]) -> str:
    from mn_molecular_design_studio.cache_provenance import referenced_files
    return hashlib.sha256(json.dumps({"schema": SCHEMA, "cache_contract": 2, "kind": kind, "params": params,
        "referenced_contents": referenced_files(params), "upstream": sorted(upstream)}, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def scope_root(owner_id: str, project_id: str) -> Path:
    scope = hashlib.sha256(f"{owner_id}:{project_id}".encode()).hexdigest()
    return app_home() / "pipelines" / scope


class PipelineDraftConflictError(ValueError):
    pass


def save_definition(graph: dict, owner_id: str, project_id: str, *, version=False,
                    expected_revision: str | None = None, for_run=False) -> dict:
    """Save an editable revision, or pin a run snapshot without replacing its draft."""
    from mn_molecular_design_studio.cluster.config import atomic_json

    if expected_revision is not None and (not isinstance(expected_revision, str)
            or not re.fullmatch(r"[a-f0-9]{64}", expected_revision)):
        raise ValueError("Use the revision from the saved pipeline draft.")
    graph = clean_graph(graph)
    root = scope_root(owner_id, project_id) / graph["id"]
    root.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256(json.dumps(graph, sort_keys=True).encode()).hexdigest()
    payload = {"graph": graph, "revision": digest, "saved_at": datetime.now(timezone.utc).isoformat()}
    draft = root / "draft.json"
    with (root / ".draft.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            current = json.loads(draft.read_text(encoding="utf-8"))
        except FileNotFoundError:
            current = None
        if current is not None:
            _require_editable_pipeline(current)
        current_revision = current["revision"] if current is not None else None
        if not for_run and expected_revision != current_revision and digest != current_revision:
            raise PipelineDraftConflictError("The saved draft has changed. Open the saved draft or use Save as… to keep your edits separately.")
        if version or for_run:
            version_path = root / "versions" / f"{digest}.json"
            version_path.parent.mkdir(exist_ok=True)
            if not version_path.exists():
                atomic_json(version_path, payload)
        if current is None or (not for_run and digest != current_revision):
            atomic_json(draft, payload)
        elif digest == current_revision and not for_run:
            return current
    return payload


def _pipeline_draft_path(owner_id, project_id, pipeline_id):
    if not re.fullmatch(r"[a-f0-9]{32}", pipeline_id):
        raise ValueError("Invalid pipeline ID.")
    return scope_root(owner_id, project_id) / pipeline_id / "draft.json"


def _require_editable_pipeline(pipeline):
    if pipeline.get("trashed_at"):
        raise PipelineDraftConflictError("Restore this pipeline from Trash before editing or running it.")
    if pipeline.get("archived_at"):
        raise PipelineDraftConflictError("Restore this archived pipeline or save a separate copy.")


def require_active_draft(owner_id: str, project_id: str, pipeline_id: str) -> None:
    """Check the saved draft on the organizer before dispatching to a worker."""
    path = _pipeline_draft_path(owner_id, project_id, pipeline_id)
    try:
        draft = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return
    _require_editable_pipeline(draft)


def _require_pipeline_revision(revision):
    if not isinstance(revision, str) or not re.fullmatch(r"[a-f0-9]{64}", revision):
        raise ValueError("Use the revision from the saved pipeline.")


def _read_saved_pipeline(path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError as exc:
        raise LookupError("Saved pipeline not found.") from exc


def _set_pipeline_status(owner_id, project_id, pipeline_id, *, field, enabled, expected_revision):
    from mn_molecular_design_studio.cluster.config import atomic_json

    _require_pipeline_revision(expected_revision)
    if type(enabled) is not bool:
        raise ValueError(f"{field.removesuffix('_at')} must be true or false.")
    draft = _pipeline_draft_path(owner_id, project_id, pipeline_id)
    if not draft.is_file():
        raise LookupError("Saved pipeline not found.")
    other_status = "archived_at" if field == "trashed_at" else "trashed_at"
    with (draft.parent / ".draft.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        current = _read_saved_pipeline(draft)
        if current["revision"] != expected_revision:
            raise PipelineDraftConflictError("The saved pipeline has changed. Open the latest revision.")
        if current.get(other_status):
            _require_editable_pipeline(current)
        if bool(current.get(field)) != enabled:
            if enabled:
                current[field] = datetime.now(timezone.utc).isoformat()
            else:
                current.pop(field, None)
            atomic_json(draft, current)
    return current


def set_draft_archived(owner_id: str, project_id: str, pipeline_id: str, *,
                       archived: bool, expected_revision: str) -> dict:
    """Archive or restore a draft while keeping its graph and version IDs."""
    return _set_pipeline_status(owner_id, project_id, pipeline_id, field="archived_at",
                                enabled=archived, expected_revision=expected_revision)


def set_draft_trashed(owner_id: str, project_id: str, pipeline_id: str, *,
                      trashed: bool, expected_revision: str) -> dict:
    """Move a saved pipeline to Trash or restore its exact saved revision."""
    return _set_pipeline_status(owner_id, project_id, pipeline_id, field="trashed_at",
                                enabled=trashed, expected_revision=expected_revision)


def _verified_definition(path, pipeline_id):
    """Reject partial writes, misplaced snapshots and edits outside the revision protocol."""
    draft = json.loads(path.read_text(encoding="utf-8"))
    graph = draft.get("graph") if isinstance(draft, dict) else None
    if (not isinstance(graph, dict) or not re.fullmatch(r"[a-f0-9]{32}", pipeline_id)
            or graph.get("id") != pipeline_id or not isinstance(draft.get("saved_at"), str)
            or not isinstance(graph.get("name"), str) or not isinstance(graph.get("nodes"), list)
            or not isinstance(graph.get("edges"), list)):
        raise ValueError("Invalid saved pipeline record.")
    digest = hashlib.sha256(json.dumps(graph, sort_keys=True).encode()).hexdigest()
    if draft.get("revision") != digest:
        raise ValueError("The pipeline no longer matches its saved revision.")
    return draft


def find_definition(owner_id: str, project_id: str, pipeline_id: str) -> dict | None:
    """Read the current draft status without enumerating sibling drafts or versions."""
    path = _pipeline_draft_path(owner_id, project_id, pipeline_id)
    try:
        return _verified_definition(path, pipeline_id)
    except FileNotFoundError:
        return None


def list_definitions(owner_id: str, project_id: str, *, include_archived=False, include_trashed=False) -> list[dict]:
    definitions = []
    for path in scope_root(owner_id, project_id).glob("*/draft.json"):
        try:
            draft = _verified_definition(path, path.parent.name)
            if (draft.get("archived_at") and not include_archived) or (draft.get("trashed_at") and not include_trashed):
                continue
            draft["versions"] = len(list((path.parent / "versions").glob("*.json")))
            definitions.append(draft)
        except (OSError, ValueError, RecursionError):
            continue
    return sorted(definitions, key=lambda d: d["saved_at"], reverse=True)


def _template_summary(template):
    return {key: value for key, value in template.items() if key != "graph"} | {
        "steps": len(template["graph"]["nodes"]),
    }


SHARED_TEMPLATE_STARTERS = {
    "protein_design": ("Protein design", "Start with a target, design a new fold, or redesign a saved structure."),
    "unidock_active_learning": ("Large-library screen", "Screen a registered compound library over successive rounds."),
    "md_simulation": ("OpenMM simulation", "Prepare a complex, run a simulation, and analyze the trajectory."),
    "docked_pose_shortlist": ("Docked poses to MD shortlist", "Refine and compare saved docking poses, then review a shortlist for MD."),
    "md_analysis": ("Analyze an MD run", "Open a saved production segment and summarize its trajectory."),
    "opengbsa_analysis": ("OpenGBSA", "Estimate binding enthalpy from a saved MD production segment."),
    **{key: (recipe.name, recipe.description) for key, recipe in RECIPES.items()},
}

PROTEIN_DESIGN_STARTING_POINTS = (
    {"label": "Design against a target", "routes": (
        {"id": "protein_design", "label": "RFdiffusion3 · separate evaluation"},
        {"id": "protein_design_native", "label": "BindCraft2 · native evaluation"},
        {"id": "protein_design_turbocraft2", "label": "TurboCraft2 · native evaluation"},
        {"id": "protein_design_rfd4_native", "label": "RFD4-Proteina"},
        {"id": "protein_design_rfd4_external", "label": "RFD4-Proteina Engine"},
        {"id": "protein_design_rfd4_openbind_cuda", "label": "RFD4 (CUDA) → OpenBind-0 (CUDA)"},
        {"id": "protein_design_comparison", "label": "Compare BindCraft2 and RFD4"},
        {"id": "protein_design_idr", "label": "Peptide / IDR · template-based recognition"},
    )},
    {"label": "Design a new fold", "routes": (
        {"id": "protein_design_new_fold", "label": "Design a new fold"},
    )},
    {"label": "Redesign an existing structure", "routes": (
        {"id": "protein_design_redesign", "label": "Redesign an existing structure"},
    )},
)
_PROTEIN_DESIGN_NAMES = {route["id"]: route["label"] for point in PROTEIN_DESIGN_STARTING_POINTS for route in point["routes"]}


def shared_template_starting_points(template_id):
    if template_id in _PROTEIN_DESIGN_NAMES:
        return copy.deepcopy(PROTEIN_DESIGN_STARTING_POINTS)
    return ()


def _protein_design_starter(template_id):
    from mn_molecular_design_studio.scientific_tasks import new_task_graph

    if template_id == "protein_design_turbocraft2":
        from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program

        graph, target = add_block(blank_program(), "target")
        graph, design = add_block(graph, "turbocraft2", source=target)
        graph, _ = add_block(graph, "results", source=design)
        return graph
    if template_id == "protein_design_rfd4_openbind_cuda":
        from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program

        graph, target = add_block(blank_program(), "target")
        graph, design = add_block(graph, "rfd4_engine_cuda", source=target)
        graph, prediction = add_block(graph, "prediction_openbind0_cuda", source=design)
        graph, _ = add_block(graph, "results", source=prediction)
        predictor = next(node for node in graph["nodes"] if node["id"] == prediction)
        predictor["data"]["params"].update(target_use_msa=False, use_target_template=False, num_recycles=5)
        return graph
    if template_id == "protein_design_redesign":
        # The Target Structure picker already supports saved structures and uploads.
        kinds = ("target", "esm_if1", "esmfold", "results")
        graph = new_graph("blank")
        graph["nodes"] = [
            {"id": kind, "position": {"x": 50 + 340 * index, "y": 160},
             "data": {"kind": kind, "label": label, "params": {}}}
            for index, (kind, label) in enumerate(zip(kinds, (
                "Starting structure", "ESM-IF1 sequence redesign", "ESMFold structure check", "Results",
            )))
        ]
        graph["edges"] = [
            {"id": f"{source}-to-{target}", "source": source, "target": target,
             "sourceHandle": "out", "targetHandle": "in"}
            for source, target in zip(kinds, kinds[1:])
        ]
        return graph
    if template_id == "protein_design_new_fold":
        graph = new_task_graph("new_protein_fold")
    elif template_id == "protein_design_idr":
        graph = new_task_graph("template_peptide_idr")
    elif template_id == "protein_design_native":
        graph = new_task_graph("targeted_protein_binder", {"methods": ["bindcraft2"]})
    elif template_id in {"protein_design_rfd4_native", "protein_design_rfd4_external"}:
        from mn_molecular_design_studio.pipeline_blocks import add_block, blank_program

        kind = "rfd4_full" if template_id == "protein_design_rfd4_native" else "rfd4_engine"
        graph, target = add_block(blank_program(), "target")
        graph, design = add_block(graph, kind, source=target)
        graph, _ = add_block(graph, "results", source=design)
    elif template_id == "protein_design_comparison":
        from mn_molecular_design_studio.candidate_pipeline import new_pipeline

        graph = new_pipeline(generators=["bindcraft2_generator", "rfd4"], predictors=["boltz2"], mode="modular_design")
    else:
        graph = new_task_graph("targeted_protein_binder")
    for node in graph["nodes"]:
        if node["data"]["kind"] == "results":
            node["data"]["label"] = "Results"
        elif node["data"]["kind"] == "esmfold":
            node["data"]["label"] = "ESMFold structure check"
    return graph


def can_edit_shared_templates(user):
    return user.get("role") == "admin" and user.get("username") == "research_instructor"


def _shared_template_root():
    return app_home() / "pipelines" / "shared-templates"


def _shared_template_path(template_id):
    if (template_id not in SHARED_TEMPLATE_STARTERS and template_id not in _PROTEIN_DESIGN_NAMES
            and not re.fullmatch(r"[a-f0-9]{32}", template_id)):
        raise ValueError("Invalid template ID.")
    return _shared_template_root() / f"{template_id}.json"


def _template_revision(graph):
    return hashlib.sha256(json.dumps(graph, sort_keys=True).encode("utf-8")).hexdigest()


def _stable_starter_ids(graph):
    """Make generated starter previews reproducible across requests and workers.

    The canvas assigns fresh UUIDs to new blocks and wires. Only normalize those
    on factory-generated templates. Named nodes and all saved graphs keep their IDs.
    """
    namespace = uuid.UUID(graph["id"])
    random_id = re.compile(r"[0-9a-f]{12}4[0-9a-f]{3}[89ab][0-9a-f]{15}")
    replacements = {}
    for index, node in enumerate(graph["nodes"]):
        if random_id.fullmatch(node["id"]):
            identifier = uuid.uuid5(namespace, f"node/{index}/{node['data']['kind']}").hex
            replacements[node["id"]] = identifier
            node["id"] = identifier
    for index, edge in enumerate(graph["edges"]):
        for key in ("source", "target"):
            edge[key] = replacements.get(edge[key], edge[key])
        if random_id.fullmatch(edge["id"]):
            edge["id"] = uuid.uuid5(namespace, f"edge/{index}").hex
    for group in graph.get("layout_groups", []):
        group["members"] = [replacements.get(member, member) for member in group["members"]]


def get_shared_pipeline_template(template_id: str, *, gallery=None) -> dict:
    path = _shared_template_path(template_id)
    points = shared_template_starting_points(template_id)
    try:
        record = (gallery or Gallery(path.parent)).read(path)
        # Older publications may still contain selections. Keep their revision
        # for optimistic locking, but never send those inputs to a new reader.
        record["graph"] = _portable_template_graph(record["graph"])
    except FileNotFoundError:
        if template_id in SHARED_TEMPLATE_STARTERS:
            name, description = SHARED_TEMPLATE_STARTERS[template_id]
        elif points:
            name = _PROTEIN_DESIGN_NAMES[template_id]
            description = SHARED_TEMPLATE_STARTERS["protein_design"][1]
        else:
            raise LookupError("Shared pipeline template not found.") from None
        graph_id = hashlib.sha256(template_id.encode("utf-8")).hexdigest()[:32]
        if template_id in RECIPES:
            starter = RECIPES[template_id].build()
        else:
            starter = _protein_design_starter(template_id) if points else new_graph(template_id)
        graph = clean_graph({**starter, "id": graph_id, "name": name})
        _stable_starter_ids(graph)
        record = {"id": template_id, "name": name, "description": description,
                  "revision": _template_revision(graph), "graph": graph}
    if points:
        record["starting_points"] = points
    return record


def shared_template_ids(*, gallery=None):
    for key in (gallery or Gallery(_shared_template_root())).ids():
        if re.fullmatch(r"[a-f0-9]{32}", key):
            yield key
    yield from SHARED_TEMPLATE_STARTERS


def list_shared_pipeline_templates() -> list[dict]:
    gallery = Gallery(_shared_template_root())
    records = [_template_summary(get_shared_pipeline_template(key, gallery=gallery))
               for key in shared_template_ids(gallery=gallery)]
    return sorted(records, key=lambda item: item.get("saved_at", ""), reverse=True)


_TEMPLATE_INPUT_FIELDS = {
    "bioemu2_structure_text", "centroid_manifest", "condition_spec", "dna_sequences", "feature_manifest",
    "library_id", "ligand", "ligand_ccd_codes", "ligand_selection", "ligand_smiles", "manual_ids",
    "motif_example", "partner_protein_sequences", "protein_selection", "protein_sequences", "rna_sequences",
    "docking_sources", "connected_score_threshold", "target_contacts", "run_reference", "scaffold_ids",
    "selected_candidate_ids", "selected_docking_poses", "target_name",
    "target_protein_sequences", "target_sequence", "target_source_molecule_id", "target_source_structure_id",
    "topology_relative_path", "worker_nodes", "gpu_selection", "ssh_user", "deadline_at",
    "gpu_device", "workstation_selection", "option_id", "project_id", "job_id", "run_id", "source_job", "source_step",
    "analysis_run", "analysis_item", "profile_digest",
    "dataset_id", "molecule_id", "structure_id", "sequence", "smiles",
    "chain", "chains", "chain_ids", "hotspots", "coldspots", "fixed_residues", "designed_residues",
    "fixed_sequence_positions", "non_binding_residues", "motif_residues", "bias_aa_per_residue",
    "omit_aa_per_residue", "transmembrane_buried", "transmembrane_interface", "atom_conditions",
    "ori_token", "ligands", "ligand_formal_charges_json", "trim_ranges_json", "bias_by_res_json",
    "input_files", "avoid_structures", "also_bind_structures", "grouped_inputs", "source_job_reference",
    "md_selections", "compound_name", "design_yaml", "target_msa_a3m", "rna_secondary_structure",
    "pharmacophore_query", "ligand_key", "binder_template", "contacts", "bioemu2_contacts", "bioemu2_potentials",
    "motif_atom_spec", "motif_contig", "scaffold_edits", "scaffold_name",
    "source_segments", "expected_source_sha256", "structure_templates", "input_preparation_history_text",
    "campaign_name", "library_name", "job_name", "compound_id", "candidate_ids", "chain_id",
    "ligand_value", "ligand_ccd_overrides", "receptor_selection", "contact_residue", "contact_atom",
    "preparation_recipe", "residue_mapping", "redesign_residues", "fixed_atoms", "uniprot",
    "pharmacophore_json", "pharmacophore_posp", "json_config", "accept_alphafold3_terms", "import_to_database",
    "center_x", "center_y", "center_z", "size_x", "size_y", "size_z",
}


def _template_settings(value, *, fields=(), workflow_fields=()):
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import is_user_input_path_key

    if isinstance(value, dict):
        # A switch such as pack_side_chains isn't a chain selection. Only trust
        # scalar options at their declared level, never arbitrary override JSON.
        types = {f["name"]: f["type"] for f in fields}
        portable = {}
        for key, child in value.items():
            if key in _TEMPLATE_INPUT_FIELDS:
                continue
            kind = types.get(key)
            if key == "yaml_protocol":
                if kind in {"select", "str"} and child in _BOLTZGEN_PROTOCOLS:
                    portable[key] = child
                continue
            if kind in {"select", "boolean", "number"} or (
                    kind == "bool" and type(child) is bool or kind == "int" and type(child) is int
                    or kind == "float" and type(child) in (float, int) and math.isfinite(child)):
                portable[key] = child
                continue
            if (is_user_input_path_key(key) or key == "sequences"
                    or key.endswith(("_project_id", "_job_id", "_run_id", "_uri", "_paths", "_sequence",
                                     "_chain", "_chains", "_chain_id", "_dataset_id", "_dataset_ids",
                                     "_structure_id", "_structure_ids", "_molecule_id", "_molecule_ids"))):
                continue
            nested = workflow_fields if key == "workflow_parameters" else ()
            portable[key] = _template_settings(child, fields=nested)
        return portable
    if isinstance(value, list):
        return [_template_settings(child) for child in value]
    return value


def _portable_template_graph(graph):
    graph = clean_graph(graph)
    if "task_configuration" in graph:
        graph["task_configuration"] = _template_settings(graph["task_configuration"])
        graph["task_configuration"].pop("inputs", None)
    for settings in (graph.get("candidate_execution"), graph.get("shared_campaign"),
                     *(node["data"].get("execution") for node in graph["nodes"])):
        if settings is not None:
            for key in ("deadline_at", "gpu_device", "workstation_selection", "workstation_batches", "workstation_pool"):
                settings.pop(key, None)
            if "placement" in settings and settings["placement"] not in ("auto", "local"):
                settings["placement"] = "auto"
    for node in graph["nodes"]:
        data = node["data"]
        if data.pop("retained_run_dir", ""):
            data["enabled"] = True
        data.pop("interface_overrides", None)
        tile = tile_workflows.TILES.get(data["kind"])
        params = _template_settings(data["params"], fields=NODE_CATALOG[data["kind"]]["fields"],
                                    workflow_fields=tile_workflows.parameter_descriptors(tile.workflow) if tile else ())
        for key in ("engine_overrides_json", "options_json"):
            if params.get(key):
                settings = json.loads(params[key])
                portable = _template_settings(settings)
                if portable != settings:
                    params[key] = json.dumps(portable)
        data["params"] = params
    return clean_graph(graph)


def save_shared_pipeline_template(graph: dict, *, template_id: str | None = None,
                                  name: str | None = None, expected_revision: str | None = None) -> dict:
    """Publish a portable recipe or update the same shared template revision."""
    graph = _portable_template_graph(graph)
    name = graph["name"] if name is None else name
    if not isinstance(name, str) or not 1 <= len(name.strip()) <= 160:
        raise ValueError("Enter a template name of 1 to 160 characters.")
    if not graph["nodes"]:
        raise ValueError("Add a step before saving a template.")
    validate_graph(graph, allow_incomplete=True)
    name = name.strip()
    if template_id is None:
        if expected_revision is not None:
            raise ValueError("Choose the shared template to update.")
        # Reserve a stable identity for a named publication from this canvas so a retry is safe.
        identity = json.dumps([graph["id"], name], ensure_ascii=False)
        template_id = hashlib.sha256(identity.encode("utf-8")).hexdigest()[:32]
    else:
        _require_pipeline_revision(expected_revision)
    path = _shared_template_path(template_id)
    graph = {**graph, "name": name}
    gallery = Gallery(path.parent)
    if gallery.replica:
        from .pipeline_template_library import preview
        graph = dict(preview(graph), name=name, id=template_id if re.fullmatch(r"[a-f0-9]{32}", template_id) else graph["id"])
    with gallery.edit():
        try:
            current = get_shared_pipeline_template(template_id, gallery=gallery)
        except LookupError:
            current = None
        if current:
            graph["id"] = current["graph"]["id"]
        revision = _template_revision(graph)
        if current and revision == current["revision"]:
            return current
        if expected_revision != (current and current["revision"]):
            raise PipelineDraftConflictError("The shared template has changed. Open the latest template and apply your changes again.")
        record = {"id": template_id, "name": name, "revision": revision, "graph": graph,
                  "saved_at": datetime.now(timezone.utc).isoformat()}
        if current and "description" in current:
            record["description"] = current["description"]
        gallery.write(path, record)
        if (points := shared_template_starting_points(template_id)):
            record["starting_points"] = points
    return record


def save_pipeline_template(owner_id: str, project_id: str, pipeline_id: str, *,
                           name: str, expected_revision: str) -> dict:
    """Publish a reusable shared template from a saved project pipeline."""
    _require_pipeline_revision(expected_revision)
    current = _read_saved_pipeline(_pipeline_draft_path(owner_id, project_id, pipeline_id))
    _require_editable_pipeline(current)
    if current["revision"] != expected_revision:
        raise PipelineDraftConflictError("The saved pipeline has changed. Open the latest revision.")
    return _template_summary(save_shared_pipeline_template(current["graph"], name=name))


def template_draft(graph: dict) -> dict:
    """Create an independent draft, including from an edited preview or legacy template."""
    draft = _portable_template_graph({**graph, "id": uuid.uuid4().hex})
    if not draft["nodes"]:
        raise ValueError("This template has no steps.")
    validate_graph(draft, allow_incomplete=True, require_files=False)
    return draft


def use_shared_pipeline_template(template_id: str) -> dict:
    return template_draft(get_shared_pipeline_template(template_id)["graph"])


def list_pipeline_templates(owner_id: str, project_id: str) -> list[dict]:
    templates = []
    gallery = Gallery(scope_root(owner_id, project_id) / "templates")
    for identifier in gallery.ids():
        try:
            templates.append(_template_summary(gallery.read(gallery.root / f"{identifier}.json")))
        except (OSError, ValueError, TypeError, KeyError):
            continue
    return sorted(templates, key=lambda item: item["created_at"], reverse=True)


def new_pipeline_from_template(owner_id: str, project_id: str, template_id: str) -> dict:
    if not re.fullmatch(r"[a-f0-9]{32}", template_id):
        raise ValueError("Invalid template ID.")
    path = scope_root(owner_id, project_id) / "templates" / f"{template_id}.json"
    try:
        record = Gallery(path.parent).read(path)
    except FileNotFoundError as exc:
        raise LookupError("Pipeline template not found.") from exc
    return template_draft({**record["graph"], "name": record["name"]})


def list_versions(owner_id: str, project_id: str, pipeline_id: str) -> list[dict]:
    if not re.fullmatch(r"[a-f0-9]{32}", pipeline_id):
        raise ValueError("Invalid pipeline ID.")
    versions = []
    for path in (scope_root(owner_id, project_id) / pipeline_id / "versions").glob("*.json"):
        try:
            version = _verified_definition(path, pipeline_id)
            if version["revision"] == path.stem:
                versions.append(version)
        except (OSError, ValueError, RecursionError):
            continue
    return sorted(versions, key=lambda d: d["saved_at"], reverse=True)


NODE_CATALOG["rfd4"]["inputs"][0]["optional"] = True
for _kind in RFD4_FOLDING_NODES:
    NODE_CATALOG[_kind]["inputs"][0]["optional"] = True

WORKFLOW_ROLES = {
    "design.rfd4_proteina": "Design engine",
    CUDA_WORKFLOW: "Design pipeline",
    GENERATION_ONLY_WORKFLOW: "Design engine",
    "refolding.rfd4_proteina": "Structure prediction engine",
    CUDA_FOLDING_WORKFLOW: "Structure prediction engine",
    **{workflow: "Sequence design engine" for workflow in inverse_folding_input.WORKFLOWS.values()},
    **{workflow:'Design engine' for workflow in generator_input.WORKFLOWS.values()},
    "design.rfdiffusion3": "Design engine",
    "design.rfpeptides": "Design engine · downstream sequence design available",
    "design.rfdiffusion_classic": "Design engine · pipeline available",
    "design.bindcraft2": "Design pipeline", "design.boltzgen": "Design pipeline",
    "design.freebindcraft": "Design pipeline",
    "design.turbocraft2": "Design pipeline",
    "design.bindcraft2_generator": "Design engine", "design.boltzgen_generator": "Design engine",
    "design.pxdesign": "Design pipeline", "design.proteina_complexa": "Design pipeline",
    "design.proteina_complexa_generate": "Design engine",
    "design.genie3": "Design engine · pipeline available",
    "design.protpardelle_1c": "Design engine · pipeline available",
    "design.esmfold2_binder": "Design engine · downstream pipeline available",
    "sequence.foundry_mpnn": "Sequence design engine", "sequence.ligandmpnn": "Sequence design engine",
    "analysis.ipsae": "Result analysis", "analysis.rosetta": "Result analysis",
}


# Shared by the canvas and REST/MCP template discovery.
LEGACY_STARTER_TEMPLATES = {"Active-learning docking": "unidock_active_learning",
                 "Foundry · RFD3 → MPNN → RF3": "foundry",
                 "Kejia IDR · Template threading → ProteinMPNN → AF2": "kejia_idr",
                 "Peptide Trap · Rosetta interface design → AF2 → analysis": "peptide_trap",
                 "Antibody CDRs · Existing designs → SAbR → AbMPNN → sequence analysis": "abmpnn_cdr_redesign",
                 "PXDesign · MPNN → AF2 + Protenix":"pxdesign","RFdiffusion · MPNN → AF2":"rfdiffusion",
                 "Genie3 · MPNN → AF2 template":"genie3","Protpardelle-1C · MPNN → ESMFold":"protpardelle",
                 "ESMFold2 Binder Design → ProteinMPNN → RF3":"esmfold2_binder",
                 "Generator comparison · initial sequences → optional SolubleMPNN → Boltz-2 + analysis":"all_generators_boltz2",
                 "VHH binders · BindCraft2 + BoltzGen + ESMFold2 → Boltz-2":"vhh_design",
                 "RFD4 Protein Binder → Boltz-2 → interface analysis":"rfd4_protein_binder",
                 "RFD4 binder campaign · Native refold → automatic acceptance":"rfd4_binder_acceptance_campaign",
                 "RFD4 Small-Molecule Pocket Design → Boltz-2":"rfd4_small_molecule",
                 "RFD4 Enzyme Motif Scaffolding → Boltz-2":"rfd4_enzyme",
                 "Cofolding · Protein monomer":"cofold_protein",
                 "Cofolding · Protein / protein":"cofold_protein_protein",
                 "Cofolding · Protein / ligand":"cofold_protein_ligand",
                 "Cofolding · Protein / DNA":"cofold_protein_dna",
                 "Cofolding · Protein / RNA":"cofold_protein_rna",
                 "Cofolding · Protein / macrocyclic peptide":"cofold_protein_macrocyclic",
                 "Blank canvas": "blank"}

# Navigation changes do not migrate or reinterpret saved graphs. All former IDs,
# hidden native recipes and generated-result handoffs remain constructible.
from mn_molecular_design_studio.scientific_tasks import TASKS
for _kind, _specification in NODE_CATALOG.items():
    if _specification['category'] in {'Design engine', 'Design pipeline'}:
        _specification['scientific_workflow'] = workflow_capability(_kind)

MAIN_STARTERS = {
    "Binder design": "targeted_protein_binder",
    "Peptide / IDR design": "template_peptide_idr",
    "Structure prediction and cofolding": "molecular_structure_prediction",
    "Docking and library screening": "small_molecule_hit_prioritization",
    "Molecular dynamics": "md_analysis",
    "Analysis of saved results": "accepted_complex_analysis",
}
STARTER_TEMPLATES = (
    MAIN_STARTERS | {label: mode for mode, label in MODES.items()}
    | {spec["label"]: key for key, spec in TASKS.items() if key not in MAIN_STARTERS.values()}
    | {"Multi-Generator Binder Design & Evaluation": "multi_generator_binder",
       "Prepare complex → OpenMM → MD Analysis": "md_simulation",
       "Docked poses to MD shortlist": "docked_pose_shortlist", "Blank canvas": "blank"}
)
SUPPORTED_TEMPLATE_IDS = (set(LEGACY_STARTER_TEMPLATES.values()) | set(STARTER_TEMPLATES.values())
                          | {'bindcraft2', 'boltzgen', 'complexa', 'rfdiffusion_beta_pairing'}
                          | {key + '_generated' for key in ('complexa', 'rfdiffusion', 'genie3', 'pxdesign',
                                                           'protpardelle', 'kejia_idr', 'peptide_trap', 'rfdiffusion_beta_pairing')})


from mn_molecular_design_studio import pipeline_tile_workflows as tile_workflows, tool_settings
from mn_molecular_design_studio.md_repetition import OPENMM_MD_NODES

# These ports are available to both the manual editor and the executable graph.
NODE_CATALOG["active_library"]["inputs"] = [
    {"id": "features", "label": "Prepared fingerprints", "accepts": ["fingerprint_manifest"], "optional": True}]
NODE_CATALOG["active_seed"]["inputs"] = [
    {"id": "centroids", "label": "Prepared centroids", "accepts": ["centroid_manifest"], "optional": True}]
NODE_CATALOG["active_results"]["outputs"] = [
    {"id": "out", "label": "Completed screening run", "type": "screening_run"}]
NODE_CATALOG["docked_pose_source"]["inputs"] = [
    {"id": "screen", "label": "Completed screening run", "accepts": ["screening_run"], "optional": True}]
NODE_CATALOG["docked_pose_source"]["outputs"].append(
    {"id": "pose_evidence", "label": "Saved engine poses", "type": "ligand_pose_evidence"})

NODE_CATALOG["interaction_reference"] = _spec(
    "interaction_reference", "Reference interaction profile", "Input",
    "Choose a saved Native Ligand Interactions pose. Reuse its measured contacts across comparisons.",
    output="interaction_profile", formats=(), fields=[
        field("analysis_run", "Interaction analysis", "", kind="text"),
        field("analysis_item", "Analyzed pose", "", kind="text"),
        field("profile_digest", "Verified profile", "", kind="text")])
NODE_CATALOG["interaction_reference"]["outputs"][0]["label"] = "Reference contacts"
NODE_CATALOG["interaction_similarity"] = _spec(
    "interaction_similarity", "Compare ligand interactions", "Analysis",
    "Compare each analyzed pose with the connected reference by residue, backbone or side chain and interaction type.",
    accepts=["prediction", "candidates"], output="candidates", formats=())
NODE_CATALOG["interaction_similarity"]["inputs"].append(
    {"id": "reference", "label": "Reference contacts", "accepts": ["interaction_profile"]})

NODE_CATALOG["tanimoto_diversity"] = _spec(
    "tanimoto_diversity", "Tanimoto diversity", "Collection",
    "Keep representatives from each chemical cluster. Uses feature Morgan fingerprints (radius 2, "
    "1024 bits, chirality). The first matching leader wins. Leave ranking blank to keep input order.",
    accepts=["candidates", "prediction"], output="candidates", formats=(), fields=[
        field("similarity_threshold", "Tanimoto similarity", .60, minimum=.01, maximum=1., section="basic"),
        field("cluster_limit", "Maximum clusters", 25, minimum=1, maximum=1000, section="basic"),
        field("members_per_cluster", "Compounds per cluster", 3, minimum=1, maximum=1000, section="basic"),
        field("ranking_metric", "Rank by measurement (optional)", "", kind="text", section="basic"),
        field("energy_tiebreak", "Break ties by lower Rosetta interface energy", False, kind="boolean", section="basic",
              help="Use only with comparable FastRelax scores. Missing energies rank last within a tie."),
        field("higher_is_better", "Higher scores first", False, kind="boolean", section="basic"),
    ])
NODE_CATALOG["tanimoto_diversity"]["outputs"] = [
    {"id": "out", "label": "Representatives", "type": "candidates"},
    {"id": "fail", "label": "Other compounds", "type": "candidates"},
    {"id": "unresolved", "label": "Review", "type": "candidates"},
]

NODE_CATALOG["compound_set_export"] = _spec(
    "compound_set_export", "Build compound set from passing poses", "Collection",
    "Take the connected passing poses, retain their compound IDs and chemistry, and share the new set across docking engines.",
    accepts=["candidates", "prediction"], output="compound_set", formats=(), fields=[])
NODE_CATALOG["compound_set_export"]["outputs"][0]["label"] = "Compound set"

NODE_CATALOG["ligand_pose_collection"] = _spec(
    "ligand_pose_collection", "Collect ligand-pose evidence", "Collection",
    "Collect ligand poses from multiple engines in the same receptor frame. Preserve each engine's evidence.",
    accepts=["ligand_pose_evidence"], output="ligand_pose_evidence", formats=(), fields=[
       field("criterion", "Target panel criterion", screening_panel.REPORT, kind="select",
             options=screening_panel.CRITERIA, section="basic",
             help="Used in Target panel mode. Require accepts a contact from any engine. Avoid requires a measured absence across all engines."),
       field("panel_slot", "Target number in panel results", 1, minimum=1, maximum=100,
             help="Use a different number for each target. This identifies its measurements in filters and exports.")])
NODE_CATALOG["ligand_pose_collection"]["inputs"][0].update(label="Ligand-pose evidence", multiple=True)
NODE_CATALOG["ligand_pose_collection"]["outputs"][0]["label"] = "Ligand-pose collection"

NODE_CATALOG["ligand_pose_consensus"] = _spec(
    "ligand_pose_consensus", "Compare ligand poses across engines", "Analysis",
    "Compare engines within each receptor frame and join the results by compound ID.",
    output="candidates", formats=(), fields=[
       field("comparison_mode", "Compare", screening_panel.PAIR, kind="select", section="basic",
             options=[screening_panel.PAIR, screening_panel.PANEL],
             help="Target panel applies the criterion set on each pose collection."),
       field("reference_contact", "Contact required for each reference vote", screening_panel.REPORTED,
             kind="select", section="basic", options=list(screening_panel.REFERENCE_CONTACTS),
             help="Use the same site on each reference engine. Angle support requires native bonded-hydrogen evidence."),
       field("rmsd_cutoff", "Pose agreement RMSD (Å)", 2., minimum=.01, maximum=20., section="basic"),
       field("minimum_agreeing_engines", "Minimum agreeing engines", 2, minimum=2, maximum=10, section="basic")])
NODE_CATALOG["ligand_pose_consensus"]["inputs"] = [
    {"id": "alpha", "label": "Reference receptor poses", "accepts": ["ligand_pose_evidence"]},
    {"id": "beta", "label": "Additional receptor poses", "accepts": ["ligand_pose_evidence"], "multiple": True}]

NODE_CATALOG["compound_set_input"] = _spec(
    "compound_set_input", "Compound set", "Input", "Use one saved compound selection across docking and cofolding branches.",
    output="compound_set", fields=[field("compound_set_file", "Compound set", "", kind="text", section="basic")],
)
NODE_CATALOG["compound_set_input"]["outputs"][0]["label"] = "Compound set"

NODE_CATALOG["sequence_set_input"] = _spec(
    "sequence_set_input", "Sequence collection", "Input",
    "Use one or more protein sequences as independent prediction inputs.",
    output="sequence_set", formats=(), fields=[field("sequences", "Protein sequences", "", kind="text", section="basic")],
)
NODE_CATALOG["sequence_set_input"]["outputs"][0]["label"] = "Sequence collection"
NODE_CATALOG["structure_set_input"] = _spec(
    "structure_set_input", "Structure collection", "Input",
    "Select one or more saved coordinate files and pass the full selection to connected steps.",
    output="structure_set", fields=[field("structure_paths", "Structures", [], kind="json", section="basic")],
)
NODE_CATALOG["structure_set_input"]["outputs"][0]["label"] = "Structure collection"
NODE_CATALOG["cofold_input"]["inputs"] = [
    {"id": handle, "label": label, "accepts": [artifact], "optional": True}
    for handle, label, artifact in (
        ("target", "Target structure", "target"), ("sequences", "Target sequences", "sequence_set"),
        ("partners", "Partner sequences", "sequence_set"), ("compounds", "Compounds", "compound_set"),
    )
]
for _kind in (*inverse_folding_input.ENGINES, *RFD4_FOLDING_NODES):
    NODE_CATALOG[_kind]["inputs"][0]["accepts"].append("structure_set")

NODE_CATALOG["ligand_sdf_input"] = _spec(
    "ligand_sdf_input", "Ligand SDF", "Input", "Choose a saved ligand structure from Datasets.",
    output="ligand_sdf", formats=("sdf",),
    fields=[field("ligand_sdf", "Ligand SDF", "", kind="text", section="basic")],
)
NODE_CATALOG["ligand_sdf_input"]["outputs"][0]["label"] = "Ligand SDF"
NODE_CATALOG["ligand_sdf_input"]["modalities"] = ["Ligand"]

# SAbR already runs in the graph executor and annotates the input structures.
NODE_CATALOG["sabr"]["workflow_aliases"] = ["analysis.sabr"]
# Saved candidates and standalone template inputs share the AF2 editor.
NODE_CATALOG["af2"]["workflow_aliases"] = ["refolding.af2_initial_guess_input"]
_MD_STEP_DESCRIPTIONS = {
    "tile_complex_prepare": "Connect a protein–ligand PDB or select one from Datasets, then repair or trim the protein for simulation.",
    "tile_md_amber_prepare": "Parameterize and solvate the protein–ligand complex. Pass its Amber topology and starting coordinates to a simulation step.",
    "tile_md_openmm": "Equilibrate the system and run production MD. Use a connected Amber system or prepare the complex and ligand here.",
    "tile_md_openmm_omm_cuda": "Equilibrate the system and run production MD with the OMM CUDA nonbonded force.",
    "tile_opengbsa": "Estimate MM/GBSA binding enthalpy from one production segment. Connect a simulation or a Saved MD run.",
}
for _kind, _tile in tile_workflows.TILES.items():
    _node = _spec(
        _kind, _tile.label, _tile.category,
        _MD_STEP_DESCRIPTIONS.get(_kind, "Run the registered Studio tool and retain its native Results."),
        output=_tile.output, workflow=_tile.workflow, formats=("pdb", "cif")
        if _tile.output in {"candidates", "prediction"} else (),
        fields=[field("workflow_parameters", "Tool settings", tool_settings.initial_settings(_tile.workflow),
                      kind="object", section="basic",
                      help="Settings from the registered workflow. Connected inputs supply their corresponding fields.")],
    )
    _node["fields"][0]["workflow"] = _tile.workflow
    if _tile.design_modes:
        _node["fields"].append(field("ligand_design_mode", "Design mode", "", kind="select",
                                     options=["", *_tile.design_modes], section="basic"))
    _node["inputs"] = [
        {"id": handle, "label": tile_workflows.PORT_LABELS[artifact],
         "accepts": [artifact, "backbone", "sequence", "prediction"] if artifact == "candidates" else [artifact],
         "optional": True}
        for handle, artifact in _tile.inputs
    ]
    _node["outputs"][0]["label"] = tile_workflows.PORT_LABELS.get(_tile.output, _tile.output)
    for _port in _node["inputs"]:
        if _port["id"] == "structures":
            _port.update(accepts=["structure_set", "target"], label="Starting structures")
    if _kind == "tile_complex_prepare":
        _node["inputs"][0].update(label="Structure to prepare", accepts=["target", "prepared_complex", "candidates"])
    if _kind == "tile_af3_jax":
        _node["inputs"][0]["label"] = "Protein template"
    if _kind == "tile_tmol":
        _node["inputs"][0]["accepts"] = ["candidates", "prediction"]
        _node["inputs"][0]["label"] = "Structures to score or refine"
        _node["outputs"][0]["label"] = "TMol structures"
    NODE_CATALOG[_kind] = _node
# Keep the general result socket available to older saved pipelines. The
# additional typed socket requests the geometry needed for pose comparison.
NODE_CATALOG["tile_pose_redocking"]["outputs"].append(
    {"id": "pose_evidence", "label": "Pose evidence", "type": "ligand_pose_evidence"})

NODE_CATALOG["results"]["inputs"][0]["accepts"].extend(
    sorted(set(tile.output for tile in tile_workflows.TILES.values()) -
           set(NODE_CATALOG["results"]["inputs"][0]["accepts"]))
)


def _declared_output_metrics(kind: str, spec: dict | None = None) -> list[dict]:
    """Return metric declarations from the registry or shared output vocabulary."""
    spec = spec or NODE_CATALOG[kind]
    if kind == "interaction_similarity":
        from .interaction_profile import METRICS

        return [dict(field=field, label=label, unit=unit, method="Reference interactions")
                for field, label, unit in METRICS]
    explicit = spec.get("output_metrics")
    if explicit is not None:
        return copy.deepcopy(list(explicit))
    try:
        from mn_molecular_design_studio.output_vocabulary import measure_capabilities
        metrics = list(measure_capabilities(kind))
        if not metrics and spec.get("engine_profile"):
            metrics = list(measure_capabilities(spec["engine_profile"]))
    except (ImportError, KeyError, TypeError, ValueError):
        metrics = []
    if kind == "docked_pose_assess":
        metrics.extend([
            dict(field="shortlist_target_direct_hbond_residues", label="Selected residues with a direct H-bond",
                 unit="count", method="Contact rules"),
            dict(field="posebusters_failed_test_count", label="Failed PoseBusters checks",
                 unit="count", method="PoseBusters"),
        ])
    if kind in {"tile_hybrid_pose_assessment", "tile_pose_redocking", "docked_pose_assess"}:
        metrics.append({"field": "target_hydrogen_bond_regions", "label": "Residue regions with a direct hydrogen bond",
                        "unit": "count", "method": "Native ligand interactions"})
    if kind == "ligand_pose_consensus":
        metrics.extend({"field": field, "label": label, "unit": unit, "method": "Cross-engine pose comparison"}
                       for field, label, unit in (
            ("primary_pose_consensus_pass", "Primary pose agreement", "0 or 1"),
            ("primary_side_chain_hbond", "Primary side-chain hydrogen bond", "0 or 1"),
            ("primary_angle_supported", "Primary angle-supported side-chain H-bond", "0 or 1"),
            ("primary_posebusters_pass", "Primary PoseBusters pass", "0 or 1"),
            ("counter_any_residue_hbond", "Counter-receptor hydrogen bond", "0 or 1"),
            ("counter_any_proximity", "Counter-receptor proximity within 4.5 Å", "0 or 1"),
            ("counter_evaluated_engines", "Counter engines with H-bond evidence", "count"),
            ("primary_consensus_engine_count", "Agreeing primary engines", "count"),
            ("primary_t3_pharmit_fraction", "Primary Pharmit match", "fraction"),
            ("counter_t3_pharmit_fraction", "Counter-receptor Pharmit match", "fraction")))
    return metrics


def capability_contract(kind: str, spec: dict | None = None) -> dict:
    """Project an existing NODE_CATALOG registration into a uniform tool contract.

    The node catalog remains the sole registry. This contract merely gives the
    canvas, Filter node, and tests one consistent view of its declared ports,
    parameters, output metrics, and execution constraints.
    """
    spec = spec or NODE_CATALOG[kind]
    return {
        "operation": kind,
        "category": spec.get("category", ""),
        "inputs": [{
            "id": port.get("id", "in"),
            "label": port.get("label", "Input"),
            "artifact_types": list(port.get("accepts") or []),
            "required": not bool(port.get("optional")),
            "multiple": bool(port.get("multiple")),
        } for port in spec.get("inputs") or []],
        "outputs": [{
            "id": port.get("id", "out"),
            "label": port.get("label", "Output"),
            "artifact_types": [port.get("type")] if port.get("type") else [],
            "metrics": _declared_output_metrics(kind, spec),
        } for port in spec.get("outputs") or []],
        "parameters": copy.deepcopy(spec.get("fields") or []),
        "constraints": {
            "parameter_fields": {
                item["name"]: {key: copy.deepcopy(item[key]) for key in ("min", "max", "options") if key in item}
                for item in spec.get("fields") or []
            },
            "formats": list(spec.get("formats") or []),
            "molecule_tasks": list(spec.get("molecule_tasks") or []),
            "target_types": list(spec.get("target_types") or []),
            "component_types": list(spec.get("component_types") or []),
            "requires_target_structure": bool(spec.get("requires_target_structure")),
            "workflow": spec.get("workflow"),
            "execution": copy.deepcopy(spec.get("execution_requirements") or {}),
        },
    }


def matching_artifact_type(output: dict, input_port: dict) -> str | None:
    return min(set(output["artifact_types"]) & set(input_port["artifact_types"]), default=None)


def connection_restriction(source_kind: str, target_kind: str, artifact_type: str,
                           *, source_handle="out", target_handle="in") -> str | None:
    if source_kind == "run_source":
        from mn_molecular_design_studio.run_graph import compatible
        if not compatible(target_kind):
            return ("Run results must connect to a tool with a compatible saved-collection input. "
                    "Connect analysis before cohort ranking or merging.")
    if (artifact_type == _ACTIVE_STATE
            and (source_kind, source_handle, target_kind, target_handle) not in SCREENING_WIRES):
        return "Use the connections defined by the active-learning docking template."
    return None


def connected_target(graph, node_id, *, handle=None):
    """Follow a target socket through Interface Constraints to its structure."""
    from mn_molecular_design_studio.binder_pipeline import effective_interface_constraints

    nodes = {item["id"]: item["data"] for item in graph["nodes"]}

    def resolve(destination, seen, required_handle=None):
        for edge in graph["edges"]:
            if edge["target"] != destination or (required_handle and edge.get("targetHandle", "in") != required_handle):
                continue
            source_id = edge["source"]
            source = nodes.get(source_id)
            if source_id in seen or not source or not source.get("enabled", True):
                continue
            params = source.get("params", {})
            if source.get("kind") == "target":
                return params
            if source.get("kind") == "binder_context":
                target = resolve(source_id, seen | {source_id})
                if target is not None:
                    return {**target, **effective_interface_constraints(params, target)}
        return None

    return resolve(node_id, {node_id}, handle)


def connection_compatibility(source_kind: str, target_kind: str, *, source_handle: str = "out", target_handle: str = "in") -> dict:
    """Explain compatibility using the ports exposed by registered contracts."""
    if source_kind not in NODE_CATALOG or target_kind not in NODE_CATALOG:
        return {"compatible": False, "reason": "One of the selected operations is not registered."}
    source = capability_contract(source_kind)
    target = capability_contract(target_kind)
    output = next((item for item in source["outputs"] if item["id"] == source_handle), None)
    input_port = next((item for item in target["inputs"] if item["id"] == target_handle), None)
    if output is None or input_port is None:
        return {"compatible": False, "reason": "The selected connection port is not declared by its operation."}
    artifact_type = matching_artifact_type(output, input_port)
    if artifact_type:
        if restriction := connection_restriction(source_kind, target_kind, artifact_type,
                                                source_handle=source_handle, target_handle=target_handle):
            return {"compatible": False, "reason": restriction}
        return {"compatible": True, "artifact_type": artifact_type, "reason": "Compatible scientific artifact types."}
    produced = output["artifact_types"]
    accepted = input_port["artifact_types"]
    return {"compatible": False, "reason": (
        f"{source['operation']} outputs {', '.join(produced) or 'no artifacts'} on {output['label']}; "
        f"{target['operation']} accepts {', '.join(accepted) or 'no artifacts'} on {input_port['label']}."
    )}


def filter_metric_options(graph: dict, node_id: str, observed_candidates=()) -> list[dict]:
    """Discover filterable measurements from upstream contracts and actual rows."""
    nodes = {item.get("id"): item for item in graph.get("nodes", [])}
    incoming: dict[str, list[str]] = {}
    for edge in graph.get("edges", []):
        if edge.get("target") and edge.get("source"):
            incoming.setdefault(edge["target"], []).append(edge["source"])
    pending = list(incoming.get(node_id, []))
    ancestors = []
    seen = set()
    while pending:
        current = pending.pop(0)
        if current in seen:
            continue
        seen.add(current)
        ancestors.append(current)
        upstream = nodes.get(current, {}).get("data", {})
        if (upstream.get("kind") == "ligand_pose_consensus"
                and upstream.get("params", {}).get("comparison_mode") == screening_panel.PANEL):
            # Raw engine measurements are nested in the evidence. Only panel
            # measurements are directly available on the joined compound row.
            continue
        pending.extend(incoming.get(current, []))

    options: dict[tuple[str, str], dict] = {}
    for ancestor in reversed(ancestors):
        node = nodes.get(ancestor) or {}
        kind = (node.get("data") or {}).get("kind")
        if kind not in NODE_CATALOG:
            continue
        spec = NODE_CATALOG[kind]
        declared = _declared_output_metrics(kind, spec)
        if kind == "ligand_pose_consensus" and node["data"]["params"].get("comparison_mode") == screening_panel.PANEL:
            declared = screening_panel.metrics_for(
                nodes[key]["data"] for key in incoming.get(ancestor, [])
                if key in nodes and nodes[key]["data"]["kind"] == "ligand_pose_collection")
        for metric in declared:
            field_name = str(metric.get("field") or metric.get("key") or "").strip()
            if not field_name:
                continue
            options[(field_name, str(metric.get("method") or ""))] = {
                **copy.deepcopy(metric), "field": field_name, "availability": "declared",
            }

    if observed_candidates:
        from mn_molecular_design_studio.output_vocabulary import candidate_output, candidate_evidence
        counts: dict[str, int] = {}
        definitions = {}
        for candidate in observed_candidates:
            for field_name, value in (candidate.get("metrics") or {}).items():
                if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
                    continue
                counts[str(field_name)] = counts.get(str(field_name), 0) + 1
                definitions[str(field_name)] = {"field": str(field_name), "label": str(field_name), "unit": "native",
                                                "method": str(candidate.get("source_tool") or "source tool"), "direction": ""}
            try:
                normalized = candidate_output(candidate).get("metrics") or {}
            except (KeyError, TypeError, ValueError):
                normalized = {}
            for field_name, value in normalized.items():
                if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
                    continue
                counts[str(field_name)] = counts.get(str(field_name), 0) + 1
                definitions[str(field_name)] = {"field": str(field_name), "label": str(field_name), "unit": "typed",
                                                "method": "Studio output vocabulary", "direction": ""}
            try:
                records = candidate_evidence(candidate)
            except (KeyError, TypeError, ValueError):
                records = []
            for record in records:
                evidence = record.get("candidate") or {}
                for field_name, value in (evidence.get("metrics") or {}).items():
                    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
                        continue
                    selector = f"evidence/{record.get('stage')}/{record.get('source_tool')}/{record.get('candidate_id')}/{field_name}"
                    counts[selector] = counts.get(selector, 0) + 1
                    definitions[selector] = {"field": selector, "label": f"{record.get('stage')} · {record.get('source_tool')} · {field_name}",
                                             "unit": "native", "method": str(record.get("source_tool") or "source tool"), "direction": ""}
        for field_name, count in counts.items():
            definition = definitions[field_name]
            key = (field_name, str(definition.get("method") or ""))
            options[key] = {**options.get(key, {}), **definition,
                            "availability": "observed", "observed_candidates": count}

    return sorted(options.values(), key=lambda item: (str(item.get("label") or item["field"]).casefold(), item["field"]))


# Expose the projection with each registered node so the canvas and future
# adapters consume the same declarations without maintaining a second registry.
for _kind, _specification in NODE_CATALOG.items():
    _specification["capabilities"] = capability_contract(_kind, _specification)
