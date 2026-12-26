"""Allowlisted, schema-checked CLI access to app workflows.

Workflow IDs are the public local-automation names. They map to existing app
workflow functions and job groups; the CLI never imports or executes a function
named by an untrusted request.
"""

from __future__ import annotations

import importlib
import inspect
import json
import math
import types
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal, Union, get_args, get_origin, get_type_hints

from mn_molecular_design_studio.engine.workflow_engine.core.central_scheduler import submission_priority
from mn_molecular_design_studio.engine.workflow_engine.core.local_worker import spawn_worker_for_run
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
from mn_molecular_design_studio.engine.workflow_engine.core.workflow_queue import enqueue_workflow_call
from mn_molecular_design_studio.engine.workflow_engine.services.local_automation import (
    AutomationError,
    job_reference,
    resolve_job,
)


WORKFLOW_SCHEMA_VERSION = 1
_schema_only_paths = ContextVar("studio_schema_only_paths", default=False)


@contextmanager
def deferred_path_validation():
    """Check request types before remote files are staged; execution validates them."""
    token = _schema_only_paths.set(True)
    try:
        yield
    finally:
        _schema_only_paths.reset(token)


def _request_priority(payload: dict[str, Any]) -> int:
    priority = payload.get("priority", 0)
    if type(priority) is not int or not 0 <= priority <= 1000:
        raise AutomationError("priority must be an integer from 0 to 1000.")
    return priority


_INTERNAL_PARAMETERS = frozenset(
    {
        "existing_job",
        "_defer_finish",
        "progress_callback",
        "internal_parent_run_dir",
        "internal_parent_task_group",
        "internal_parent_role",
        "internal_parent_engine",
        "run_dir",
        "resume",
        "input_zip_bytes",
        "table_bytes",
        "task_group",
        "job_type",
        "tool_name",
        "direct_candidates",
        "direct_input",
        "_runtime",
    }
)
_COMMON_REFOLDING_FIELDS = frozenset(
    {
        "models", "max_records", "num_loops", "num_sampling_steps", "seed", "device", "docker_image",
        "run_pyrosetta_input_metrics", "pyrosetta_nprocs", "run_common_interface_metrics",
        "run_predicted_rosetta_metrics", "run_pymol_metrics", "run_esmfold2", "esmfold2_modes",
        "esmfold2_use_target_msa", "run_af2_initial_guess", "af2_num_recycles", "af2_multimer",
        "af2_use_initial_guess", "af2_use_binder_template", "af2_use_interface_template",
        "run_boltz2_initial_guess", "boltz2_use_target_template", "boltz2_use_target_msa",
        "boltz2_recycling_steps", "boltz2_sampling_steps", "boltz2_diffusion_samples",
        "boltz2_write_full_pae", "run_rf3", "rf3_checkpoint_path", "rf3_use_target_msa",
        "rf3_use_target_template", "rf3_recycles", "rf3_num_steps", "rf3_diffusion_batch_size",
        "rf3_seed", "run_openfold3", "openfold3_checkpoint_path", "openfold3_use_target_msa",
        "openfold3_num_diffusion_samples", "openfold3_num_model_seeds", "openfold3_num_recycles",
        "openfold3_use_msa_server", "run_protenix", "protenix_use_msa", "protenix_cycle",
        "protenix_diffusion_steps", "protenix_samples", "run_protenix_v1", "protenix_v1_model_name",
        "protenix_v1_use_msa", "protenix_v1_use_template", "protenix_v1_use_default_params",
        "protenix_v1_cycle", "protenix_v1_diffusion_steps", "protenix_v1_samples", "run_protenix_v2",
        "protenix_v2_model_name", "protenix_v2_use_msa", "protenix_v2_use_template",
        "protenix_v2_use_default_params", "protenix_v2_cycle", "protenix_v2_diffusion_steps",
        "protenix_v2_samples", "run_boltzgen_fold", "boltzgen_recycling_steps", "boltzgen_sampling_steps",
        "boltzgen_diffusion_samples", "run_colabfold", "colabfold_cache_dir", "colabfold_msa_source",
        "msa_repository_dir", "require_real_target_msa", "colabfold_num_recycles", "colabfold_num_models",
        "colabfold_use_target_templates", "colabfold_use_target_msa", "colabfold_max_template_hits",
        "colabfold_gpu_device", "run_alphafast_af3", "alphafast_db_dir", "alphafast_weights_dir",
        "alphafast_batch_size", "alphafast_num_recycles", "alphafast_use_target_templates",
        "alphafast_query_only_msa", "alphafast_gpu_device", "gpu_device", "target_override_pdb",
        "target_override_chains",
    }
)


@dataclass(frozen=True)
class WorkflowSpec:
    workflow_id: str
    module: str
    function: str
    task_group: str
    tool: str
    job_type: str
    description: str
    mode: str = "queued"


def _spec(
    workflow_id: str,
    module: str,
    function: str,
    group: str,
    tool: str,
    job_type: str,
    description: str,
    mode: str = "queued",
) -> WorkflowSpec:
    return WorkflowSpec(workflow_id, f"mn_molecular_design_studio.engine.workflow_engine.workflows.{module}", function, group, tool, job_type, description, mode)


_SPECS = (
    _spec("library.prepare", "library_preparation", "run_library_preparation", "library-preparation", "library_preparation", "library_preparation", "Register external library metadata and prepare a compact Parquet fingerprint table using CPU worker processes across selected Studio computers inside one scheduled Studio job."),
    _spec("library.centroids", "library_preparation", "run_library_centroid_preparation", "library-preparation", "library_centroids", "library_centroids", "Create a diverse centroid library with balanced random chunks, parallel CPU workers across computers, and a sampled final comparison or representative merging."),
    _spec("library.seed_dock", "library_preparation", "run_library_seed_docking", "ligand-docking", "unidock_pro", "ligand_docking", "Sample registered library centroids reproducibly and dock them with Uni-Dock Pro, retaining external library provenance."),
    _spec("ligand.complex.prepare", "ligand_tools", "run_ligand_complex_prepare", "ligand-preparation", "studio_ligand_complex_preparation", "ligand_complex_preparation", "Prepare a protein or complex with PDBFixer, optional OpenMM refinement, MODELLER sequence edits, or trimming."),
    _spec("ligand.docking.vina", "ligand_tools", "run_ligand_vina", "ligand-docking", "vina", "ligand_docking", "Dock a Database compound set against a target pocket with AutoDock Vina."),
    _spec("ligand.docking.autodock_gpu", "ligand_tools", "run_ligand_autodock_gpu", "ligand-docking", "autodock_gpu", "ligand_docking", "Dock a Database compound set with AutoDock-GPU and AutoGrid affinity maps."),
    _spec("ligand.docking.gnina", "ligand_tools", "run_ligand_gnina", "ligand-docking", "gnina", "ligand_docking", "Dock a Database compound set with GNINA and CNN pose rescoring."),
    _spec("ligand.docking.unidock_pro", "ligand_tools", "run_ligand_unidock_pro", "ligand-docking", "unidock_pro", "ligand_docking", "GPU-accelerated structure-based, ligand-based, or hybrid docking with Uni-Dock Pro."),
    _spec("ligand.docking.unidock_pro_assessment", "docking_assessment", "run_unidock_pro_assessment",
          "ligand-docking", "unidock_pro_assessment", "ligand_docking",
          "Run Classic or Hybrid docking and matched pose assessment on the same batch workstation."),
    _spec("ligand.docking.redock_assess", "pose_redocking", "run_pose_redocking",
          "ligand-docking", "pose_redocking", "ligand_docking",
          "Dock or cofold each compound, then run FastRelax, native interactions and Pharmit on the same worker."),
    _spec("ligand.docking.rosetta_ligand", "ligand_tools", "run_ligand_rosetta_ligand", "ligand-docking", "rosetta_ligand", "ligand_docking", "RosettaLigand docking with VSH, VSX, or convergence protocols."),
    _spec("ligand.affinity.nesso", "ligand_tools", "run_ligand_nesso", "ligand-affinity", "nesso_affinity", "ligand_affinity", "Predict protein–ligand affinity with Nesso-1; this tile returns affinity scores and does not generate a complex structure."),
    _spec("ligand.generation.lddm", "ligand_tools", "run_ligand_lddm", "ligand-generation", "lddm_generation", "ligand_generation", "Generate pocket-conditioned ligands with the LDDM CD+BB checkpoint."),
    _spec("ligand.generation.pocketxmol", "ligand_tools", "run_ligand_pocketxmol", "ligand-generation", "pocketxmol_generation", "ligand_generation", "Generate de novo ligands in a protein pocket with PocketXMol."),
    _spec("ligand.generation.omtra", "ligand_tools", "run_ligand_omtra", "ligand-generation", "omtra_generation", "ligand_generation", "Generate ligands with OMTRA's multi-condition foundation model."),
    _spec("ligand.generation.flowr_root", "ligand_tools", "run_ligand_flowr_root", "ligand-generation", "flowr_root_generation", "ligand_generation", "Generate or redesign pocket-conditioned ligands with FLOWR.root."),
    _spec("ligand.generation.conditar", "ligand_tools", "run_ligand_conditar", "ligand-generation", "conditar_generation", "ligand_generation", "Generate pocket-conditioned ligands with conDitar."),
    _spec("ligand.generation.paopt", "ligand_tools", "run_ligand_paopt", "ligand-generation", "paopt_generation", "ligand_generation", "Steer conDitar ligand generation toward selected ADMET objectives with paOPT."),
    _spec("ligand.generation.drugrpg", "ligand_tools", "run_ligand_drugrpg", "ligand-generation", "drugrpg_generation", "ligand_generation", "Generate pocket-conditioned ligands with DrugRPG."),
    _spec("ligand.generation.pfm", "ligand_tools", "run_ligand_pfm", "ligand-generation", "pfm_generation", "ligand_generation", "Generate pocket-conditioned ligands with perturbed flow matching (PFM)."),
    _spec("ligand.generation.pocketflow", "ligand_tools", "run_ligand_pocketflow", "ligand-generation", "pocketflow_generation", "ligand_generation", "Generate ligands inside a protein pocket with PocketFlow."),
    _spec("ligand.generation.pgmg", "ligand_tools", "run_ligand_pgmg", "ligand-generation", "pgmg_generation", "ligand_generation", "Generate compounds from a PGMG-compatible pharmacophore hypothesis."),
    _spec("ligand.md.gromacs", "ligand_tools", "run_ligand_gromacs_md", "ligand-md", "gromacs_md", "ligand_md", "Prepare a bound protein–ligand complex and run explicit-solvent GROMACS dynamics."),
    _spec("ligand.md.openmm", "ligand_tools", "run_ligand_openmm_md", "ligand-md", "openmm_md", "ligand_md", "Prepare a bound protein–ligand complex and run explicit-solvent OpenMM dynamics."),
    _spec("ligand.md.openmm_omm_cuda", "ligand_tools", "run_ligand_openmm_omm_cuda_md", "ligand-md", "openmm_omm_cuda_md", "ligand_md", "Run explicit-solvent OpenMM dynamics with the OMM CUDA nonbonded force."),
    _spec("ligand.md.prepare_amber", "ligand_tools", "run_prepare_amber_md", "ligand-md-prep", "amber_md_preparation", "md_preparation", "Build one solvated Amber system for reuse across MD replicas."),
    _spec("ligand.md.analysis", "md_analysis", "run_md_analysis", "md-analysis", "md_analysis", "md_analysis", "Analyze a recorded MD segment with RMSD, RMSF, radius of gyration and classified protein–ligand interactions across frames."),
    _spec("ligand.md.opengbsa", "opengbsa", "run_opengbsa_analysis", "md-analysis", "opengbsa_analysis", "opengbsa_analysis", "Estimate MM/GBSA binding enthalpy and optional per-residue contributions from a saved MD segment."),
    _spec("target.prepare", "target_prep", "enqueue_target_preparation", "target-prep", "internal_pdb_cleaner", "target_preparation", "Clean, trim, and optionally prepare MSAs for a PDB target.", "target_prepare"),
    _spec("target.crop", "target_crop", "run_target_crop", "target-crop", "internal_pdb_cropper", "target_cropping", "Crop a prepared target by residue ranges or Mol* selection coordinates."),
    _spec("target.mask", "target_masking", "create_masked_target", "target-prep", "internal_target_masker", "target_masking", "Create a mutation/masked-target job with recorded mutation details.", "direct"),
    _spec("target.refolding_candidates", "target_prep", "create_target_refolding_candidate_set", "target-prep", "target_refolding_input_builder", "target_refolding_candidate_set", "Create a target-only normalized candidate set.", "direct"),
    _spec("target.refolding_evaluation", "target_prep", "enqueue_target_refolding_evaluation", "target-refolding", "target_refolding_evaluation_engines", "target_refolding_evaluation", "Build target-only candidates and run selected refolding engines.", "target_refolding_evaluation"),
    _spec("detection.scannet", "detection", "run_scannet", "detection", "scannet", "ppi_detection", "Run ScanNet PPI/hotspot detection."),
    _spec("detection.pesto", "detection", "run_pesto", "detection", "pesto", "ppi_detection", "Run PeSTo interface detection."),
    _spec("detection.surf2spot", "detection", "run_surf2spot", "hotspot-detection", "surf2spot", "hotspot_detection", "Run Surf2Spot hotspot detection."),
    _spec("detection.masif_seed", "detection", "run_masif_seed", "detection", "masif_seed", "ppi_detection", "Run MaSIF-seed surface/site detection."),
    _spec("detection.surface_analysis", "detection", "run_surface_analysis", "detection", "surface_analysis", "surface_analysis", "Run PeSTo, ScanNet, Surf2Spot, and MaSIF-seed together on one target."),
    _spec("design.rfdiffusion_classic", "design", "run_rfdiffusion_classic", "design", "rfdiffusion_classic", "design_campaign", "Run the RFdiffusion classic design workflow."),
    _spec("design.rfdiffusion_beta_pairing", "rfdiffusion_beta_pairing", "run_rfdiffusion_beta_pairing", "design", "rfdiffusion_beta_pairing", "design_generation", "Generate RFdiffusion binder backbones with explicit target–binder β-strand SS/adjacency interface conditioning."),
    _spec("design.kejia_idr", "kejia_idr", "run_kejia_idr_threading", "design", "kejia_idr", "kejia_idr_threading", "Thread an IDR sequence fragment onto Kejia structural templates and flexibly dock the peptide. Connect ProteinMPNN and AlphaFold2 as downstream pipeline steps."),
    _spec("design.peptide_trap", "peptide_trap", "run_peptide_trap_design", "design", "peptide_trap", "peptide_trap_design", "Retarget published β-strand peptide traps with burial-pattern matching and Rosetta interface redesign. Connect independent prediction and interface analysis downstream."),
    _spec("design.bindcraft", "design", "run_bindcraft", "design", "bindcraft", "design_campaign", "Run the BindCraft 1.x vanilla workflow."),
    _spec("design.freebindcraft", "design", "run_freebindcraft", "design", "freebindcraft", "design_campaign", "Run FreeBindCraft design with TMol scoring and export AlphaFold2 PAE."),
    _spec("design.bindcraft2", "bindcraft2", "enqueue_bindcraft2_design", "design", "bindcraft2", "bindcraft2_design", "Run a native BindCraft 2 design job.", "direct"),
    _spec("design.bindcraft2_generator", "bindcraft2", "enqueue_bindcraft2_design", "design", "bindcraft2_generator", "bindcraft2_generator", "Run BindCraft2 gradient design and emit only trajectories that pass the pre-ProteinMPNN handoff gate.", "direct"),
    _spec("design.turbocraft2", "bindcraft2", "run_turbocraft2_design", "design", "turbocraft2", "turbocraft2_design", "Run the TurboCraft2 CUDA design, ProteinMPNN redesign, and validation workflow."),
    _spec("design.rfdiffusion3", "rfdiffusion3", "run_rfdiffusion3_design", "design", "rfdiffusion3", "rfdiffusion3_design", "All-atom protein, enzyme, nucleic-acid and small-molecule conditioned design with RFdiffusion3."),
    _spec("design.rfd4_proteina", "rfd4_proteina", "run_rfd4_proteina_design", "design", "rfd4_proteina", "rfd4_proteina_design", "Generate sequence and structure together with RFDiffusion4-Proteina using guided binder inputs, annotated CIFs, or native YAML/JSON conditions."),
    _spec("design.rfd4_proteina_cuda", "rfd4_proteina_cuda", "run_cuda_design", "design", "rfd4_proteina_cuda", "rfd4_proteina_cuda_design", "Generate sequence and structure with the native CUDA engine, then refold with OpenFold3 and retain PAE."),
    _spec("design.rfd4_proteina_engine_cuda", "rfd4_proteina_cuda", "run_cuda_engine", "design", "rfd4_proteina_cuda", "rfd4_proteina_cuda_engine", "Generate sequence and structure with the native CUDA engine."),
    _spec("refolding.rfd4_proteina", "rfd4_proteina", "run_rfd4_structure_prediction", "refolding", "rfd4_proteina", "rfd4_structure_prediction", "Predict protein structure with RFD4-Proteina’s own sequence-conditioned model from FASTA or a structure."),
    _spec("refolding.rfd4_proteina_cuda", "rfd4_proteina_cuda", "run_cuda_structure_prediction", "refolding", "rfd4_proteina_cuda", "rfd4_structure_prediction", "Predict protein structure with the native CUDA RFD4-Proteina model from FASTA or a structure."),
    _spec("design.rfantibody", "rfantibody", "run_rfantibody_design", "design", "rfantibody", "rfantibody_design", "Run RFdiffusion, ProteinMPNN and RF2 antibody or nanobody design."),
    _spec("design.rfantibody_mimosa", "rfantibody", "run_rfantibody_design", "design", "rfantibody_mimosa", "rfantibody_design", "Run paper-based MIMOSA geometry or sequence-fixed guidance with the RFantibody VHH workflow."),
    _spec("design.rfpeptides", "rfpeptides", "run_rfpeptides_design", "design", "rfpeptides", "rfpeptides_design", "Generate cyclic peptide binder backbones with the RFpeptides RFdiffusion protocol."),
    _spec("design.rfdiffusion3_foundry", "design", "run_rfdiffusion3_foundry", "design", "rfdiffusion3_foundry", "design_campaign", "Run RFdiffusion3 / Foundry design."),
    _spec("design.boltzgen", "design", "run_boltzgen", "design", "boltzgen", "design_campaign", "De novo protein binder design with BoltzGen's protein-anything protocol."),
    _spec("design.boltzgen_mimosa", "design", "run_boltzgen", "design", "boltzgen_mimosa", "design_campaign", "Run paper-based MIMOSA geometry or sequence-fixed guidance with BoltzGen nanobody templates."),
    _spec("design.boltzgen_generator", "design", "run_boltzgen", "design", "boltzgen_generator", "design_generation", "Generate BoltzGen backbones only; sequence redesign, refolding, and ranking are separate steps."),
    _spec("design.pxdesign", "design", "run_pxdesign", "design", "pxdesign", "design_campaign", "Run PXDesign."),
    _spec("design.genie3", "design", "run_genie3", "design", "genie3", "design_campaign", "Run Genie3."),
    _spec("design.esmfold2_binder", "esm_binder", "run_esmfold2_native_binder_design", "design", "esmfold2_binder_design", "design_campaign", "Run Biohub ESMFold2 gradient-guided binder design."),
    _spec("design.esmfold2_screening", "esm_binder", "run_esmfold2_binder_screening", "design", "esmfold2_binder", "esmfold2_binder_screening", "Run the app's ESMFold2 binder sequence screening workflow."),
    _spec("design.protpardelle_1c", "design", "run_protpardelle_1c", "design", "protpardelle_1c", "design_campaign", "Run Protpardelle-1c binder generation."),
    _spec("design.proteina_complexa", "design", "run_proteina_complexa", "design", "proteina_complexa", "design_campaign", "Full protein binder, ligand binder, and motif + ligand design pipelines with generation, sequence design, refolding and native filtering."),
    _spec("design.proteina_complexa_generate", "design", "run_proteina_complexa_generation", "design", "proteina_complexa_generator", "design_generation", "Generate protein binders, ligand binders, and motif scaffolds with backbone and sequence. Choose sequence redesign and structure prediction separately on the pipeline canvas."),
    _spec("design.pxdesign_generate", "generators", "run_pxdesign_generation", "design", "pxdesign_generator", "design_generation", "Generate protein binder backbones with PXDesign. Choose sequence redesign and evaluation on the pipeline canvas."),
    _spec("design.rfdiffusion_generate", "generators", "run_rfdiffusion_generation", "design", "rfdiffusion_generator", "design_generation", "Generate or diversify protein backbones with target, motif, fold, or symmetry conditioning."),
    _spec("design.genie3_generate", "generators", "run_genie3_generation", "design", "genie3_generator", "design_generation", "Generate binder, unconditional, or motif-conditioned structures with Genie3."),
    _spec("design.protpardelle_generate", "generators", "run_protpardelle_generation", "design", "protpardelle_generator", "design_generation", "Generate protein structures with sidechain, motif, partial diffusion, and multichain conditioning."),
    _spec("sequence.mpnn", "mpnn", "run_mpnn_sequence_design", "design", "ligandmpnn", "sequence_design", "Design sequences from structures or project designs using ProteinMPNN, LigandMPNN, SolubleMPNN, HyperMPNN, AbMPNN or membrane models."),
    _spec("sequence.abmpnn", "mpnn", "run_abmpnn_sequence_design", "design", "abmpnn", "sequence_design", "Redesign selected antibody CDRs with AbMPNN, using SAbR numbering while keeping the framework and target fixed."),
    _spec("analysis.sabr", "sabr", "run_sabr_annotation", "analysis", "sabr", "antibody_numbering", "Number antibody chains and annotate CDRs with SAbR; optionally save a renumbered structure copy."),
    _spec("sequence.esm_if1", "inverse_folding", "run_esm_if1", "design", "esm_if1", "sequence_design", "Design protein sequences from any structure with ESM-IF1, optionally using other chains as structural context."),
    _spec("sequence.caliby", "inverse_folding", "run_caliby", "design", "caliby", "sequence_design", "Design or score sequences with Caliby or SolubleCaliby, using single structures or structural ensembles."),
    _spec("sequence.boltzgen_inverse", "inverse_folding", "run_boltzgen_inverse", "design", "boltzgen_inverse", "sequence_design", "Use BoltzGen's inverse-folding model on existing structures from any generator or prediction engine."),
    _spec("sequence.ligandmpnn", "sequence_design", "run_ligandmpnn_sequence_design", "design", "ligandmpnn", "sequence_design", "Design sequences for normalized candidates with ProteinMPNN/LigandMPNN."),
    _spec("sequence.foundry_mpnn", "sequence_design", "run_foundry_mpnn_sequence_design", "design", "foundry_mpnn", "sequence_design", "Design sequences with the Foundry MPNN workflow."),
    _spec("sequence.pipeline", "sequence_design", "enqueue_sequence_design_pipeline", "design", "ligandmpnn", "sequence_design", "Run sequence design with an optional queued refolding continuation.", "sequence_pipeline"),
    _spec("refolding.monomer", "refolding", "run_monomer_refolding_contract", "refolding-validation", "af2_monomer", "monomer_refolding", "Run a configured monomer refolding backend."),
    _spec("refolding.esmfold2_monomer", "refolding", "run_esmfold2_monomer_refolding", "refolding-validation", "esmfold2_monomer", "monomer_refolding", "Refold candidate sequences with ESMFold2."),
    _spec("refolding.esmfold2_cofolding", "esmfold2_cofolding", "run_esmfold2_cofolding", "refolding-validation", "esmfold2_cofolding", "complex_refolding", "Cofold protein sequences with the optimized ESMFold2 image."),
    _spec("refolding.af3_jax_cofolding", "af3_jax_cofolding", "run_af3_jax_cofolding", "refolding-validation", "af3_jax_cofolding", "complex_refolding", "Cofold protein and biomolecular inputs with selectable AF3-family JAX models in MN Cofolding's optimized image."),
    _spec("refolding.optimized_prediction", "optimized_prediction", "run_optimized_prediction", "refolding-validation", "optimized_prediction", "complex_refolding", "Run cofolding engines through the shared molecule input and prediction result format."),
    _spec("simulation.bioemu2", "bioemu2", "run_bioemu2", "simulation", "bioemu2", "bioemu2_sampling", "Sample sequence-defined protein ensembles and propagate starting proteins or CCD-defined protein–ligand complexes."),
    _spec("simulation.bioemu2_cuda", "bioemu2_cuda", "run_bioemu2_cuda", "simulation", "bioemu2_cuda", "bioemu2_cuda_sampling", "Sample sequence-defined protein ensembles and propagate proteins or CCD-defined protein–ligand complexes with native CUDA."),
    _spec("refolding.esmfold_monomer", "refolding", "run_esmfold_monomer_refolding", "refolding-validation", "esmfold", "monomer_refolding", "Refold candidate sequences with ESMFold."),
    _spec("refolding.boltz2_monomer", "refolding", "run_boltz2_monomer_refolding", "refolding-validation", "boltz2_monomer", "monomer_refolding", "Refold candidate sequences with Boltz-2 monomer mode."),
    _spec("refolding.complex", "refolding", "run_complex_refolding_contract", "refolding-validation", "af2_initial_guess", "complex_refolding", "Run a configured complex refolding backend."),
    _spec("refolding.esmfold2_complex", "refolding", "run_esmfold2_complex_validation", "refolding-validation", "esmfold2_complex_validation", "complex_refolding", "Validate candidate complexes with ESMFold2."),
    _spec("refolding.af2_initial_guess", "refolding", "run_af2_initial_guess_complex_refolding", "refolding-validation", "af2_initial_guess", "complex_refolding", "Run AlphaFold2 initial-guess complex refolding."),
    _spec("refolding.af2_initial_guess_input", "refolding", "run_af2_initial_guess_from_inputs", "refolding-validation", "af2_initial_guess", "complex_refolding", "Run AlphaFold2 initial-guess prediction from PDB templates and optional partner sequences."),
    _spec("refolding.af2_design_validation", "design_validation", "run_af2_design_validation", "refolding-validation", "af2_initial_guess", "complex_refolding", "Refold selected project designs with target-only AlphaFold2 templates."),
    _spec("refolding.boltz2_complex", "refolding", "run_boltz2_complex_refolding", "refolding-validation", "boltz2_initial_guess", "complex_refolding", "Run Boltz-2 complex refolding."),
    _spec("refolding.openfold3", "refolding", "run_openfold3_complex_refolding", "refolding-validation", "openfold3", "complex_refolding", "Run OpenFold-3 complex refolding."),
    _spec("refolding.rf3", "refolding", "run_rf3_complex_refolding", "refolding-validation", "rf3", "complex_refolding", "Run RosettaFold3 complex refolding."),
    _spec("refolding.protenix", "refolding", "run_protenix_complex_refolding", "refolding-validation", "protenix", "complex_refolding", "Run Protenix complex refolding."),
    _spec("refolding.protenix_cli", "refolding", "run_protenix_cli_complex_refolding", "refolding-validation", "protenix_v1", "complex_refolding", "Run the Protenix CLI complex-refolding workflow."),
    _spec("refolding.boltzgen_fold", "refolding", "run_boltzgen_fold_complex_refolding", "refolding-validation", "boltzgen_fold", "complex_refolding", "Run BoltzGen Fold complex refolding."),
    _spec("analysis.ipsae", "analysis", "run_ipsae_analysis_contract", "analysis", "ipsae", "analysis", "Analyze saved complexes in the shared ipSAE container: PAE-derived interface scores, structure contacts and B-factors, hotspot satisfaction, binder RMSD, and optional sequence-mapped preservation of the designed residue-contact pattern; no predictor is launched."),
    _spec("structure.tmol", "tmol", "run_tmol", "analysis", "tmol", "tmol_structure_analysis",
          "Score, minimize, or FastRelax saved molecular structures using TMol on a GPU."),
    _spec("analysis.rosetta", "analysis", "run_rosetta_metrics_contract", "analysis", "rosetta_metrics", "analysis", "Calculate PyRosetta interface and energy metrics from saved complex structures."),
    _spec("analysis.reference_placement", "analysis", "run_reference_placement_contract", "analysis", "reference_placement", "analysis", "Fit a Database complex component into its explicitly associated reference frame using a unique exact sequence map and corresponding C-alpha atoms. This records coordinate placement only; it does not score biological accessibility."),
    _spec("analysis.reference_environment", "analysis", "run_reference_environment_contract", "analysis", "reference_environment", "analysis", "Measure static atom-pair proximity and van-der-Waals envelope overlap between an explicitly placed Database complex and resolved omitted reference regions or explicitly selected reference components. This is evidence only; it does not infer biological binding or accessibility."),
    _spec("analysis.tag_fusion_suitability", "analysis", "run_tag_fusion_suitability_contract", "analysis", "tag_fusion_suitability", "analysis", "Assess N/C-terminal tag and folded-fusion clearance against a selected Database complex interface using saved coordinates, terminal structure evidence, and explicitly declared construct completeness. This is advisory geometry, not a tag simulation or experimental result."),
    _spec("analysis.tag_fusion_context", "analysis", "run_tag_fusion_context_contract", "analysis", "tag_fusion_context", "analysis", "Extend Tag and Fusion clearance using an explicit, validated Database reference association and a saved Reference Placement Evaluation. Only resolved reference coordinates are considered; no biological accessibility or glycan score is claimed."),
    _spec("analysis.sequence_liability", "analysis", "run_sequence_liability_contract", "analysis", "sequence_liability", "analysis", "Screen selected Database protein chains for sequence motifs and structure-supported liabilities, reusing only exact-structure saved Sequence QC, Biotite, PEP-Patch, PLIP and PandaMap evidence. Alerts are advisory and do not predict experimental modification or developability."),
    _spec("analysis.binder_interface_chemistry", "analysis", "run_binder_interface_chemistry_contract", "analysis", "binder_interface_chemistry_v1", "analysis", "Measure protein–protein interface dSASA, carbon/sulfur buried area, geometry-based polar interaction evidence and author-numbered residue annotations on one exact authorized Database structure. This is distinct from Rosetta scoring and does not predict affinity."),
    _spec("analysis.binderscope", "binderscope", "run_binderscope", "analysis", "binderscope", "analysis", "Run the integrated BinderScope engine: interface chemistry, liabilities, binding modes, structural diversity and terminal suitability. Native campaigns additionally retain rejection/funnel, scaffold and supplied reference/specificity context. Saved SQL designs retain exact structure identities and original admission decisions."),
    _spec("analysis.validation_acceptance", "analysis", "run_validation_acceptance_analysis", "analysis", "validation_acceptance", "analysis", "Apply explicit acceptance filters to saved native metrics and structures without launching a prediction engine."),
    _spec("import.bindcraft", "candidate_import", "run_bindcraft_import", "candidate-import", "bindcraft_import", "candidate_import", "Import a BindCraft result folder as normalized candidates."),
    _spec("import.table", "candidate_import", "run_generic_table_import", "candidate-import", "generic_table_import", "candidate_import", "Import candidates from CSV/TSV/Excel and referenced structures."),
    _spec("benchmark.dataset", "benchmark", "run_de_novo_binder_scoring_dataset", "benchmark", "de_novo_binder_scoring_scripts", "de_novo_binder_scoring_dataset", "Run the de novo binder scoring dataset and configured structure metrics."),
    _spec("benchmark.refold_candidates", "benchmark", "enqueue_candidate_refolding_evaluation", "benchmark", "refolding_evaluation_engines", "refolding_evaluation", "Queue selected structure-prediction engines for an existing candidate set.", "candidate_refolding"),
    _spec("benchmark.precomputed_metrics", "benchmark", "run_precomputed_metric_benchmark", "benchmark", "de_novo_binder_scoring_metrics", "metric_dataset_benchmark", "Analyze precomputed benchmark metric tables."),
    _spec("benchmark.esmfold2", "benchmark", "run_esmfold2_binder_benchmark", "benchmark", "esmfold2_benchmark", "binder_benchmark", "Run the ESMFold2 binder benchmark."),
    _spec("campaign.validation_sequence", "campaigns", "run_validation_sequence", "refolding-validation", "full_validation_pipeline", "validation_sequence", "Run a configured multi-step refolding/validation lineage."),
    _spec("benchmark.refolding_capacity", "capacity_benchmark", "create_refolding_capacity_benchmark", "benchmark", "refolding_capacity_matrix", "refolding_capacity_benchmark", "Create and launch a refolding capacity matrix.", "direct"),
    _spec("benchmark.design_capacity", "capacity_benchmark", "create_design_capacity_benchmark", "benchmark", "design_generator_capacity_ladder", "design_generator_capacity_benchmark", "Create and launch a design-generator capacity ladder.", "direct"),
    _spec("benchmark.practical_capacity", "capacity_benchmark", "create_practical_capacity_benchmark_from_parent", "benchmark", "design_generator_capacity_ladder", "design_generator_capacity_benchmark", "Create a practical capacity benchmark from an existing parent run.", "direct"),
    _spec("benchmark.collection", "benchmark", "create_benchmark_collection", "benchmark", "benchmark_collection_merge", "benchmark_collection", "Merge metrics from selected completed benchmark runs.", "direct"),
    _spec("benchmark.matrix_workspace", "benchmark", "create_benchmark_matrix_workspace", "benchmark", "benchmark_matrix_workspace", "benchmark_matrix_workspace", "Create a metric-matrix workspace from selected benchmark runs.", "direct"),
)

from mn_molecular_design_studio.quality_tools import TOOLS as _QC_TOOLS
_SPECS = (*_SPECS, *(
    _spec("analysis." + key, "quality", "run_" + key, "analysis", key, "analysis",
        profile["name"] + ": analyze the selected collection in one batch with per-item status and preserved source lineage.")
    for key, profile in _QC_TOOLS.items()))
WORKFLOWS: dict[str, WorkflowSpec] = {spec.workflow_id: spec for spec in _SPECS}


def _get_function(spec: WorkflowSpec):
    module = importlib.import_module(spec.module)
    function = getattr(module, spec.function, None)
    if not callable(function):
        raise AutomationError(f"Workflow implementation is unavailable: {spec.module}.{spec.function}")
    return function


def _type_hints(function) -> dict[str, Any]:
    try:
        return get_type_hints(function)
    except Exception:
        return {}


def _parameters_for(spec: WorkflowSpec) -> dict[str, inspect.Parameter]:
    if spec.workflow_id in {"design.bindcraft2", "design.bindcraft2_generator", "design.turbocraft2",
                            "design.boltzgen", "design.boltzgen_generator", "design.boltzgen_mimosa"}:
        function = _get_function(spec)
        if spec.workflow_id in {"design.bindcraft2", "design.bindcraft2_generator"}:
            hidden = {"trajectory_only"}
        elif spec.workflow_id == "design.turbocraft2":
            hidden = {"trajectory_only", "distributed_campaign", "dispatch_worker"}
        elif spec.workflow_id == "design.boltzgen_generator":
            hidden = {"run_vanilla_pipeline", "generator_only_tile"}
        else:
            # The full BoltzGen workflow supports generation-only runs as well
            # as its bundled downstream stages. Keep the internal tile marker
            # private while exposing the actual pipeline toggle to API clients.
            hidden = {"generator_only_tile"}
        return {
            name: parameter
            for name, parameter in inspect.signature(function).parameters.items()
            if name not in hidden
            and name not in _INTERNAL_PARAMETERS
            and parameter.kind not in {inspect.Parameter.VAR_POSITIONAL, inspect.Parameter.VAR_KEYWORD}
        }
    if spec.workflow_id == "campaign.validation_sequence":
        function = _get_function(spec)
        signature = inspect.signature(function)
        parameters = {
            name: signature.parameters[name]
            for name in ("campaign_name", "steps", "cpu_cores", "gpu_device")
        }
        parameters["initial_source"] = inspect.Parameter(
            "initial_source",
            inspect.Parameter.KEYWORD_ONLY,
            default=None,
            annotation=dict[str, Any] | None,
        )
        return parameters
    if spec.mode == "target_refolding_evaluation":
        function = _get_function(spec)
        signature = inspect.signature(function)
        return {
            "target_entries": signature.parameters["target_entries"],
            "evaluation_name": signature.parameters["evaluation_name"],
            "options": inspect.Parameter(
                "options",
                inspect.Parameter.KEYWORD_ONLY,
                default={},
                annotation=dict[str, Any],
            ),
        }
    if spec.mode == "sequence_pipeline":
        return {
            "backend": inspect.Parameter("backend", inspect.Parameter.KEYWORD_ONLY, annotation=str),
            "source_run_dir": inspect.Parameter("source_run_dir", inspect.Parameter.KEYWORD_ONLY, annotation=Path),
            "candidates_jsonl": inspect.Parameter("candidates_jsonl", inspect.Parameter.KEYWORD_ONLY, annotation=Path),
            "design_kwargs": inspect.Parameter("design_kwargs", inspect.Parameter.KEYWORD_ONLY, annotation=dict[str, Any]),
            "validation_kwargs": inspect.Parameter("validation_kwargs", inspect.Parameter.KEYWORD_ONLY, default=None, annotation=dict[str, Any] | None),
        }
    if spec.mode == "candidate_refolding":
        signature = inspect.signature(_get_function(spec))
        return {
            "source_run_dir": signature.parameters["source_run_dir"],
            "candidates_jsonl": signature.parameters["candidates_jsonl"],
            "max_candidates": signature.parameters["max_candidates"],
            "selected_candidate_ids": signature.parameters["selected_candidate_ids"],
            "evaluation_name": signature.parameters["evaluation_name"],
            "options": inspect.Parameter(
                "options",
                inspect.Parameter.KEYWORD_ONLY,
                default={},
                annotation=dict[str, Any],
            ),
        }
    function = _get_function(spec)
    return {
        name: parameter
        for name, parameter in inspect.signature(function).parameters.items()
        if name not in _INTERNAL_PARAMETERS
        and parameter.kind not in {inspect.Parameter.VAR_POSITIONAL, inspect.Parameter.VAR_KEYWORD}
    }


def _type_name(annotation: Any) -> str:
    if annotation is inspect.Parameter.empty:
        return "any JSON value"
    if annotation is Any:
        return "any JSON value"
    if get_origin(annotation) is Literal:
        return "one of " + ", ".join(repr(item) for item in get_args(annotation))
    return str(annotation).replace("typing.", "").replace("<class '", "").replace("'>", "")


def _json_default(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if value is None or isinstance(value, (str, int, float, bool, list, dict)):
        return value
    return None


def workflow_catalog(*, category: str | None = None, workflow_id: str | None = None) -> list[dict[str, Any]]:
    """Return public workflow IDs and their request fields."""
    rows: list[dict[str, Any]] = []
    for spec in _SPECS:
        if workflow_id is not None and spec.workflow_id != workflow_id:
            continue
        group = spec.workflow_id.split(".", 1)[0]
        if category and group != category:
            continue
        function = _get_function(spec)
        hints = _type_hints(function)
        parameters = []
        for name, parameter in _parameters_for(spec).items():
            annotation = hints.get(name, parameter.annotation)
            item = {
                "name": name,
                "type": _type_name(annotation),
                "required": parameter.default is inspect.Parameter.empty,
            }
            if parameter.default is not inspect.Parameter.empty:
                item["default"] = _json_default(parameter.default)
            parameters.append(item)
        rows.append(
            {
                "workflow": spec.workflow_id,
                "category": group,
                "description": spec.description,
                "parameters": parameters,
            }
        )
    return rows


def _source_job_parameters(spec: WorkflowSpec, function) -> set[str]:
    if spec.workflow_id.startswith("ligand.docking.") or spec.workflow_id == "ligand.affinity.nesso":
        return {"compound_set_file"}
    if spec.workflow_id == "campaign.validation_sequence":
        return {"initial_source"}
    candidate_inputs = {"source_run_dir", "candidates_jsonl"}
    return candidate_inputs if candidate_inputs.issubset(inspect.signature(function).parameters) else set()


def workflow_schema(workflow_id: str) -> dict[str, Any]:
    try:
        spec = WORKFLOWS[workflow_id]
    except KeyError as exc:
        raise AutomationError(f"Unknown workflow '{workflow_id}'. Use 'workflow list' to see supported IDs.") from exc
    row = workflow_catalog(workflow_id=workflow_id)[0]
    function = _get_function(spec)
    request_fields = ["schema_version", "workflow", "parameters", "resources"]
    source_parameters = _source_job_parameters(spec, function)
    if source_parameters:
        request_fields.append("source_job")
    schema = {"schema_version": WORKFLOW_SCHEMA_VERSION, **row, "request_fields": request_fields}
    from mn_molecular_design_studio.quality_tools import default_cpu_workers, uses_parallel_cpu

    if uses_parallel_cpu(workflow_id):
        workers = default_cpu_workers(workflow_id)
        for field in schema["parameters"]:
            if field["name"] in {"cpu_cores", "nprocs", "workers"} and not field["required"]:
                field["default"] = workers
    if "compound_set_file" in source_parameters:
        schema["source_job_artifact"] = {"output": "generated_compound_set", "parameter": "compound_set_file"}
    from mn_molecular_design_studio.complex_analysis_batch import ASSESSMENT_METHODS, assessment_protocol
    if workflow_id in ASSESSMENT_METHODS or workflow_id in {"analysis.reference_placement", "analysis.reference_environment", "analysis.tag_fusion_context"}:
        schema["assessment_protocol"] = assessment_protocol(workflow_id)
    schema["collection_execution"] = {
        "automatic": True, "one_job_per_selection": True,
        "parameters_accepts": ["object", "array"] if spec.mode == "queued" else ["object"],
        "strategy": "native_batch_when_available",
    }
    from mn_molecular_design_studio.candidate_execution import supports
    from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
    from mn_molecular_design_studio.quality_tools import WORKFLOWS as quality_workflows
    partition_nodes = [kind for kind, node in NODE_CATALOG.items()
                       if node.get('workflow') == workflow_id and supports(kind, {'candidates_jsonl': 'schema'})]
    schema['collection_execution'].update(
        pipeline_batch_nodes=partition_nodes,
        pipeline_dispatch_time_limits=bool(partition_nodes) and not quality_workflows.get(workflow_id, {}).get('cohort', False),
        requires_complete_collection=bool(quality_workflows.get(workflow_id, {}).get('cohort')),
        batch_size_meaning='Independent items per Studio execution job; engine GPU batch sizes remain separate.',
        acceptance_filter='Optional separate workflow node; no filter is added automatically.',
    )
    if spec.mode in {"target_refolding_evaluation", "candidate_refolding"}:
        from mn_molecular_design_studio.engine.workflow_engine.workflows.benchmark import run_de_novo_binder_scoring_dataset

        option_fields = set(_COMMON_REFOLDING_FIELDS)
        if spec.mode == "target_refolding_evaluation":
            option_fields.update({"split_chain_breaks", "chain_break_mode"})
        signature = inspect.signature(run_de_novo_binder_scoring_dataset)
        hints = _type_hints(run_de_novo_binder_scoring_dataset)
        options_schema = []
        for name in sorted(option_fields):
            parameter = signature.parameters.get(name)
            if parameter is None:
                if name == "split_chain_breaks":
                    annotation, default = bool, False
                elif name == "chain_break_mode":
                    annotation, default = str, "preserve_original_chain"
                else:
                    continue
            else:
                annotation = hints.get(name, parameter.annotation)
                default = parameter.default
            options_schema.append(
                {
                    "name": name,
                    "type": _type_name(annotation),
                    "required": False,
                    "default": _json_default(default) if default is not inspect.Parameter.empty else None,
                }
            )
        schema["options_schema"] = options_schema
    from mn_molecular_design_studio.workflow_json_schema import parameters_schema
    schema["parameters_json_schema"] = parameters_schema(schema["parameters"])
    if "distributed_campaign" in schema["parameters_json_schema"]["properties"]:
        from mn_molecular_design_studio.campaign_objectives import configuration_schema
        schema["parameters_json_schema"]["properties"]["distributed_campaign"] = configuration_schema()
    if workflow_id in {"design.kejia_idr", "design.peptide_trap"}:
        from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG
        node = NODE_CATALOG[workflow_id.split(".", 1)[1]]
        properties = schema["parameters_json_schema"]["properties"]
        for field in node["fields"]:
            if field["name"] in properties:
                item = properties[field["name"]]
                item["title"] = field["label"]
                for source, target in (("min", "minimum"), ("max", "maximum"), ("options", "enum")):
                    if source in field:
                        item[target] = field[source]
        if workflow_id == "design.peptide_trap":
            from mn_molecular_design_studio.peptide_trap_input import SCAFFOLDS
            properties["scaffold_ids"] = {"anyOf": [{"type": "null"}, {"type": "array", "minItems": 1,
                "maxItems": len(SCAFFOLDS), "uniqueItems": True, "items": {"enum": list(SCAFFOLDS)}}], "default": None}
    if "options_schema" in schema:
        schema["options_json_schema"] = parameters_schema(schema["options_schema"])
    if workflow_id == 'refolding.optimized_prediction':
        from mn_molecular_design_studio import localfold
        from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES
        schema['engine_contracts'] = {'localfold': localfold.api_contract(ENGINE_PROFILES['localfold'])}
    return schema


def _resolve_path(value: Any, *, request_file: Path, field_name: str) -> Path:
    if not isinstance(value, str) or not value.strip():
        raise AutomationError(f"{field_name} must be a non-empty path or managed path URI.")
    raw = value.strip()
    if _schema_only_paths.get():
        return Path(raw)
    if raw.startswith(("app://", "reference://", "runs://")):
        path = resolve_stored_path(raw, must_exist=True)
        if path is None:
            raise AutomationError(f"{field_name} does not resolve to an existing path: {raw}")
    else:
        path = Path(raw).expanduser()
        if not path.is_absolute():
            path = request_file.parent / path
        path = path.resolve()
    if not path.exists():
        raise AutomationError(f"{field_name} does not exist: {path}")
    return path.resolve()


def _convert(value: Any, annotation: Any, *, request_file: Path, field_name: str) -> Any:
    if annotation is inspect.Parameter.empty or annotation is Any or annotation is object:
        return value
    if value is None:
        if annotation is type(None) or type(None) in get_args(annotation):
            return None
        raise AutomationError(f"{field_name} may not be null.")
    origin = get_origin(annotation)
    args = get_args(annotation)
    if origin in {Union, types.UnionType}:
        failures = []
        for choice in args:
            if choice is type(None):
                continue
            try:
                return _convert(value, choice, request_file=request_file, field_name=field_name)
            except AutomationError as exc:
                failures.append(str(exc))
        raise AutomationError(f"{field_name} has the wrong type for {_type_name(annotation)}.")
    if origin is Literal:
        if value not in args:
            raise AutomationError(f"{field_name} must be one of {', '.join(map(str, args))}.")
        return value
    if annotation is Path:
        return _resolve_path(value, request_file=request_file, field_name=field_name)
    if annotation is bool:
        if type(value) is not bool:
            raise AutomationError(f"{field_name} must be true or false.")
        return value
    if annotation is int:
        if type(value) is not int:
            raise AutomationError(f"{field_name} must be an integer.")
        return value
    if annotation is float:
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise AutomationError(f"{field_name} must be a finite number.")
        return float(value)
    if annotation is str:
        if not isinstance(value, str):
            raise AutomationError(f"{field_name} must be a string.")
        return value
    if origin in {list, tuple, set}:
        if not isinstance(value, list):
            raise AutomationError(f"{field_name} must be a JSON list.")
        item_type = args[0] if args else Any
        converted = [_convert(item, item_type, request_file=request_file, field_name=f"{field_name}[]") for item in value]
        return tuple(converted) if origin is tuple else set(converted) if origin is set else converted
    if origin is dict:
        if not isinstance(value, dict):
            raise AutomationError(f"{field_name} must be a JSON object.")
        key_type, value_type = args if len(args) == 2 else (Any, Any)
        return {
            _convert(key, key_type, request_file=request_file, field_name=f"{field_name} key"): _convert(
                child,
                value_type,
                request_file=request_file,
                field_name=f"{field_name}.{key}",
            )
            for key, child in value.items()
        }
    if isinstance(annotation, type) and isinstance(value, annotation):
        return value
    return value


def _resolve_source_job(
    parameters: dict[str, Any],
    source_job: object,
    function,
    spec: WorkflowSpec,
) -> dict[str, Any]:
    if source_job is None:
        return parameters
    if not isinstance(source_job, str) or not source_job.strip():
        raise AutomationError("source_job must be a visible job ID or code.")
    row = resolve_job(source_job, include_hidden=True)
    run_dir = Path(row["run_dir"]).resolve()
    if "compound_set_file" in _source_job_parameters(spec, function):
        from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json_raw

        result = read_json_raw(run_dir / "result.json")
        outputs = result.get("outputs") or {}
        artifact = outputs.get("generated_compound_set") if isinstance(outputs, dict) else None
        if row.get("status") != "completed" or result.get("success") is not True or not isinstance(artifact, str) or not artifact:
            raise AutomationError("Choose a completed ligand generation job with a saved compound set.")
        path = (run_dir / artifact).resolve()
        if not path.is_relative_to(run_dir) or not path.is_file():
            raise AutomationError("The source job's compound set is no longer available in its Results folder.")
        parameters["compound_set_file"] = path
        return parameters
    candidates = run_dir / "artifacts" / "normalized_candidates" / "candidates.jsonl"
    if spec.workflow_id == "campaign.validation_sequence" and "initial_source" not in parameters:
        if not candidates.is_file():
            raise AutomationError(f"Source job {row['run_id']} has no normalized candidates file: {candidates}")
        from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json

        metadata = read_json(run_dir / "metadata.json")
        parameters["initial_source"] = {
            "task_group": row.get("task_group") or metadata.get("task_group"),
            "run_id": row.get("run_id") or run_dir.name,
            "run_dir": run_dir,
            "job_code": row.get("job_code") or metadata.get("job_code"),
            "tool": row.get("tool") or metadata.get("tool"),
            "candidates_jsonl": candidates,
            "candidate_count": row.get("candidate_count"),
            "stage_counts": row.get("stage_counts") or {},
        }
        return parameters
    signature = inspect.signature(function)
    if "source_run_dir" in signature.parameters:
        parameters.setdefault("source_run_dir", run_dir)
    # Exact docking pose selectors refer to the score table and consumed
    # compound set, even when this job also published normalized candidates.
    from mn_molecular_design_studio.quality_tools import WORKFLOWS as quality_workflows
    ids = parameters.get("candidate_ids") or []
    raw_pose_selection = (quality_workflows.get(spec.workflow_id, {}).get("kind") == "ligand"
                          and bool(ids) and all(str(candidate).startswith("dockpose-") for candidate in ids))
    if "candidates_jsonl" in signature.parameters:
        if raw_pose_selection:
            if not (run_dir / "artifacts" / "docking_scores.csv").is_file():
                raise AutomationError("The source job's docking score table is unavailable.")
        elif not candidates.is_file():
            if signature.parameters["candidates_jsonl"].default is not None:
                raise AutomationError(f"Source job {row['run_id']} has no normalized candidates file: {candidates}")
        else:
            parameters.setdefault("candidates_jsonl", candidates)
    return parameters


def _resolve_campaign_initial_source(value: Any, request_file: Path) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise AutomationError("initial_source must be an object with run_dir and candidates_jsonl.")
    source = dict(value)
    for field in ("run_dir", "candidates_jsonl"):
        if field not in source:
            raise AutomationError(f"initial_source.{field} is required.")
        source[field] = str(_resolve_path(source[field], request_file=request_file, field_name=f"initial_source.{field}"))
    if not Path(source["run_dir"]).is_dir():
        raise AutomationError("initial_source.run_dir must be a directory.")
    if not Path(source["candidates_jsonl"]).is_file():
        raise AutomationError("initial_source.candidates_jsonl must be a file.")
    return source


def _validate_campaign_steps(value: Any) -> list[dict[str, Any]]:
    if not isinstance(value, list) or not value:
        raise AutomationError("steps must be a non-empty JSON list.")
    supported = {
        ("sequence_design", "ligandmpnn"),
        ("sequence_design", "foundry_mpnn"),
        ("monomer_refolding", "af2_monomer"),
        ("monomer_refolding", "boltz2_monomer"),
        ("monomer_refolding", "esmfold"),
        ("complex_refolding", "af2_initial_guess"),
        ("complex_refolding", "boltz2_initial_guess"),
        ("analysis", "ranking"),
        ("analysis", "filters"),
        ("analysis", "reports"),
    }
    normalized = []
    for index, raw in enumerate(value):
        if not isinstance(raw, dict):
            raise AutomationError(f"steps[{index}] must be an object.")
        unknown = sorted(set(raw) - {"module", "tool", "params"})
        if unknown:
            raise AutomationError(f"Unsupported field(s) in steps[{index}]: {', '.join(unknown)}")
        module, tool = raw.get("module"), raw.get("tool")
        if (module, tool) not in supported:
            raise AutomationError(f"Unsupported campaign step at index {index}: {module}/{tool}.")
        params = raw.get("params") or {}
        if not isinstance(params, dict):
            raise AutomationError(f"steps[{index}].params must be a JSON object.")
        normalized.append({"module": module, "tool": tool, "params": params})
    return normalized


def _validate_generic_parameters(
    spec: WorkflowSpec,
    value: object,
    request_file: Path,
    *,
    source_job: object = None,
) -> tuple[dict[str, Any], Any]:
    if not isinstance(value, dict):
        raise AutomationError("parameters must be a JSON object.")
    function = _get_function(spec)
    source_parameters = _source_job_parameters(spec, function)
    if source_job is not None and (
        source_parameters.union({"source_run_dir", "candidates_jsonl"}).intersection(value)
    ):
        raise AutomationError("Use source_job or explicit source paths, not both.")
    if source_job is not None and not source_parameters:
        raise AutomationError(f"source_job is not supported for {spec.workflow_id}.")
    public_parameters = _parameters_for(spec)
    unknown = sorted(set(value) - set(public_parameters))
    if unknown:
        raise AutomationError(f"Unsupported parameter(s) for {spec.workflow_id}: {', '.join(unknown)}")
    hints = _type_hints(function)
    normalized: dict[str, Any] = {}
    for name, raw in value.items():
        parameter = public_parameters[name]
        annotation = hints.get(name, parameter.annotation)
        if name == "msa_source" and spec.workflow_id in {"refolding.af3_jax_cofolding", "refolding.esmfold2_cofolding"}:
            from mn_molecular_design_studio.cofolding_msa import normalize_msa_source

            raw = normalize_msa_source(raw)
        normalized[name] = _convert(raw, annotation, request_file=request_file, field_name=name)
    if (spec.workflow_id == "analysis.pharmit_pose_match" and "pharmacophore_query" in normalized
            and not _schema_only_paths.get()):
        from mn_molecular_design_studio.engine.workflow_engine.workflows.pharmit_pose import load_reference

        try:
            load_reference(normalized["pharmacophore_query"])
        except (OSError, ValueError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id in {"design.rfd4_proteina", "refolding.rfd4_proteina", "design.rfd4_proteina_cuda",
                            "design.rfd4_proteina_engine_cuda", "refolding.rfd4_proteina_cuda"}:
        from mn_molecular_design_studio.rfd4_proteina_input import validate_run_counts

        try:
            validate_run_counts(normalized)
        except ValueError as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "refolding.rf3" and "n_recycles" in normalized:
        from mn_molecular_design_studio.engine.workflow_engine.workflows.refolding import RF3_MIN_RECYCLES

        if normalized["n_recycles"] < RF3_MIN_RECYCLES:
            raise AutomationError(f"RosettaFold3 candidate refolding requires at least {RF3_MIN_RECYCLES} recycles.")
    if "target_entries" in normalized:
        normalized["target_entries"] = _resolve_target_entries(normalized["target_entries"], request_file)
    if spec.workflow_id == "campaign.validation_sequence" and "initial_source" in normalized and normalized["initial_source"] is not None:
        normalized["initial_source"] = _resolve_campaign_initial_source(normalized["initial_source"], request_file)
    if spec.workflow_id == "campaign.validation_sequence" and "steps" in normalized:
        normalized["steps"] = _validate_campaign_steps(normalized["steps"])
    if spec.workflow_id == "design.bindcraft2_generator":
        normalized["trajectory_only"] = True
    elif spec.workflow_id == "design.bindcraft2":
        normalized["trajectory_only"] = False
    elif spec.workflow_id == "design.boltzgen_generator":
        normalized["run_vanilla_pipeline"] = False
        normalized["generator_only_tile"] = True
    elif spec.workflow_id == "design.boltzgen":
        normalized.setdefault("run_vanilla_pipeline", True)
        normalized["generator_only_tile"] = False
    if spec.workflow_id == "analysis.validation_acceptance":
        from mn_molecular_design_studio.validation_acceptance import normalize_policy
        normalized["acceptance_policy"] = normalize_policy(normalized.get("acceptance_policy"))
        limit = normalized.get("candidate_limit")
        if limit is not None and (type(limit) is not int or limit < 1):
            raise AutomationError("candidate_limit must be a positive integer when provided.")
        identifiers = normalized.get("candidate_ids")
        if identifiers is not None and (
            not identifiers or any(not isinstance(value, str) or not value.strip() for value in identifiers)
            or len(identifiers) != len(set(identifiers))
        ):
            raise AutomationError("candidate_ids must contain unique, nonempty candidate IDs.")
    if spec.mode in {"target_refolding_evaluation", "candidate_refolding"}:
        _validate_refolding_options(
            normalized.get("options") or {},
            request_file,
            allow_chain_break_options=spec.mode == "target_refolding_evaluation",
        )
    missing = [
        name
        for name, parameter in public_parameters.items()
        if parameter.default is inspect.Parameter.empty
        and name not in normalized
        and not (source_job and name in source_parameters)
    ]
    if spec.mode == "sequence_pipeline":
        missing.extend(name for name in ("backend", "source_run_dir", "candidates_jsonl", "design_kwargs") if name not in normalized and name not in missing)
    if spec.mode == "target_refolding_evaluation":
        missing.extend(name for name in ("target_entries",) if name not in normalized and name not in missing)
    if spec.mode == "candidate_refolding":
        missing.extend(name for name in ("source_run_dir", "candidates_jsonl") if name not in normalized and name not in missing)
    if spec.workflow_id == "campaign.validation_sequence" and "initial_source" not in normalized and not source_job:
        missing.append("initial_source or source_job")
    if missing:
        raise AutomationError(f"Missing required parameter(s) for {spec.workflow_id}: {', '.join(missing)}")
    return normalized, function


def _validate_resources(payload: object) -> tuple[int | None, str | None]:
    if payload is None:
        return None, None
    if not isinstance(payload, dict):
        raise AutomationError("resources must be a JSON object.")
    unknown = sorted(set(payload) - {"cpu_cores", "gpu_device", "gpu_count", "min_vram_gb", "ram_gb", "scratch_gb"})
    if unknown:
        raise AutomationError(f"Unsupported resource field(s): {', '.join(unknown)}")
    import math
    for key in ('min_vram_gb', 'ram_gb', 'scratch_gb'):
        value = payload.get(key, 0)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
            raise AutomationError(f'resources.{key} must be finite and nonnegative.')
    cpu_cores = payload.get("cpu_cores")
    if cpu_cores is not None and (type(cpu_cores) is not int or cpu_cores < 1):
        raise AutomationError("resources.cpu_cores must be a positive integer.")
    gpu_device = payload.get("gpu_device")
    if gpu_device is not None:
        if isinstance(gpu_device, bool) or not isinstance(gpu_device, (str, int)) or not str(gpu_device).strip():
            raise AutomationError("resources.gpu_device must be a selector such as 'auto', '0', 'cpu', or 'all'.")
        gpu_device = str(gpu_device).strip()
    if "gpu_count" in payload:
        count = payload["gpu_count"]
        if type(count) is not int or count < 1:
            raise AutomationError("resources.gpu_count must be a positive integer.")
        if gpu_device not in {"auto", "any"}:
            raise AutomationError("Use resources.gpu_device='auto' to request a GPU count.")
    return cpu_cores, gpu_device


def _set_resource_parameter(parameters: dict[str, Any], name: str, value: Any, *, label: str) -> None:
    provided = parameters.get(name)
    if provided is not None and str(provided) != str(value):
        raise AutomationError(f"resources.{label} conflicts with parameters.{name}.")
    parameters[name] = value


def _apply_resource_parameters(
    spec: WorkflowSpec,
    function,
    parameters: dict[str, Any],
    *,
    cpu_cores: int | None,
    gpu_device: str | None,
) -> None:
    """Apply resource choices consistently to validated and submitted requests."""
    signature = inspect.signature(function)
    if gpu_device is not None and "gpu_device" in signature.parameters:
        _set_resource_parameter(parameters, "gpu_device", gpu_device, label="gpu_device")
    if gpu_device in {"cpu", "none", "off", "false", "0-gpu"} and "device" in signature.parameters:
        _set_resource_parameter(parameters, "device", "cpu", label="gpu_device")
    if cpu_cores is not None and "cpu_cores" in signature.parameters:
        _set_resource_parameter(parameters, "cpu_cores", cpu_cores, label="cpu_cores")

    if spec.mode in {"target_refolding_evaluation", "candidate_refolding"}:
        options = parameters.setdefault("options", {})
        if gpu_device is not None:
            _set_resource_parameter(options, "gpu_device", gpu_device, label="gpu_device")
            if gpu_device in {"cpu", "none", "off", "false", "0-gpu"}:
                _set_resource_parameter(options, "device", "cpu", label="gpu_device")
        if cpu_cores is not None and options.get("run_pyrosetta_input_metrics"):
            current = options.get("pyrosetta_nprocs")
            if current is None or current == 0:
                options["pyrosetta_nprocs"] = cpu_cores
            elif type(current) is int and current > cpu_cores:
                # Keep explicit PyRosetta parallelism within the scheduler allocation.
                options["pyrosetta_nprocs"] = cpu_cores

    if spec.mode == "sequence_pipeline":
        design_kwargs = parameters.setdefault("design_kwargs", {})
        if gpu_device is not None:
            _set_resource_parameter(design_kwargs, "gpu_device", gpu_device, label="gpu_device")


def _validate_workflow_inputs(spec: WorkflowSpec, parameters: dict[str, Any]) -> None:
    if spec.workflow_id in {"simulation.bioemu2", "simulation.bioemu2_cuda"}:
        from mn_molecular_design_studio.bioemu2_structures import parse_ligand_ccd_overrides

        try:
            parse_ligand_ccd_overrides(parameters.get("ligand_ccd_overrides", ""), parameters.get("mode", "propagate"))
        except ValueError as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "simulation.bioemu2_cuda":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.bioemu2 import validate_mode_inputs
        from mn_molecular_design_studio.engine.workflow_engine.workflows.bioemu2_cuda import validate_sampling

        mode = parameters.get("mode", "propagate")
        try:
            validate_sampling(mode, parameters.get("sampler", "edm"), parameters.get("num_steps", 200))
            validate_mode_inputs(mode, has_structures=bool(parameters.get("structure_paths") or parameters.get("source_run_dir")),
                                 protein_count=sum(bool(sequence.strip()) for sequence in parameters.get("protein_sequences") or []))
        except ValueError as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "structure.tmol":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.tmol import validate_inputs
        try:
            validate_inputs(parameters)
        except ValueError as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "analysis.ligand_pose_assessment":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.ligand_pose_assessment import validate_options
        try:
            validate_options(parameters)
        except ValueError as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "analysis.binderscope":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.binderscope import validate_request
        try:
            validate_request(parameters, require_files=not _schema_only_paths.get())
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    campaign = parameters.get("distributed_campaign")
    if isinstance(campaign, dict) and campaign.get("enabled"):
        from mn_molecular_design_studio.engine.workflow_engine.workflows.distributed_campaign import validate_campaign_config
        try:
            parameters["distributed_campaign"] = validate_campaign_config({**campaign, "generator_id": spec.tool})
        except (TypeError, ValueError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id in {"library.prepare", "library.centroids", "library.seed_dock"}:
        try:
            from mn_molecular_design_studio.engine.workflow_engine.workflows import library_preparation
            validator = {
                "library.prepare": library_preparation.validate_library_request,
                "library.centroids": library_preparation.validate_library_centroid_request,
                "library.seed_dock": library_preparation.validate_library_seed_dock_request,
            }[spec.workflow_id]
            validator(parameters, require_files=not _schema_only_paths.get())
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "ligand.md.opengbsa":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.opengbsa import validate_options

        try:
            parameters.update(validate_options(parameters))
        except ValueError as exc:
            raise AutomationError(str(exc)) from exc
    elif spec.workflow_id.startswith("ligand."):
        from mn_molecular_design_studio.engine.workflow_engine.workflows.ligand_tools import validate_ligand_tool_request

        try:
            validate_ligand_tool_request(
                spec.workflow_id,
                parameters,
                require_files=not _schema_only_paths.get(),
            )
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id.startswith("detection.") and not _schema_only_paths.get():
        from mn_molecular_design_studio.engine.workflow_engine.workflows.detection import validate_surface_target

        try:
            selected = parameters.get("chain_ids")
            if spec.workflow_id == "detection.surface_analysis" and not selected:
                raise ValueError("Select at least one protein chain for surface analysis.")
            if spec.workflow_id == "detection.masif_seed":
                selected = [parameters["chain_id"]]
            chains = validate_surface_target(parameters["target_pdb"], selected or None)
            if spec.workflow_id == "detection.surface_analysis" and parameters.get("masif_chain_id") not in (None, "", *chains):
                raise ValueError("The MaSIF-seed chain must be one of the selected target chains.")
        except (ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    from mn_molecular_design_studio import inverse_folding_input
    if spec.workflow_id in inverse_folding_input.WORKFLOWS.values():
        engine = next(k for k, v in inverse_folding_input.WORKFLOWS.items() if v == spec.workflow_id)
        try:
            inverse_folding_input.prepare(engine, parameters, require_input=True)
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "sequence.mpnn":
        from mn_molecular_design_studio.mpnn_input import prepare
        try:
            prepare(parameters, require_input=True)
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "sequence.abmpnn":
        from mn_molecular_design_studio.mpnn_input import prepare
        from mn_molecular_design_studio.sabr_runtime import CDR_NAMES
        try:
            regions = parameters.get("cdr_regions") or list(CDR_NAMES)
            if not isinstance(regions, list) or not regions or not set(regions) <= set(CDR_NAMES):
                raise ValueError("Choose one or more of CDR1, CDR2, and CDR3.")
            prepare(parameters | {"model_type": "ab_mpnn", "backend": "shared_ligandmpnn"}, require_input=True)
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "analysis.sabr":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.sabr import validate_sabr_request
        try:
            validate_sabr_request(parameters, require_files=not _schema_only_paths.get())
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    from mn_molecular_design_studio import generator_input
    if spec.workflow_id in generator_input.WORKFLOWS.values():
        engine=next(k for k,v in generator_input.WORKFLOWS.items() if v==spec.workflow_id)
        try:
            generator_input.prepare_request(engine,parameters)
        except (TypeError,ValueError,OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "design.rfdiffusion3":
        from mn_molecular_design_studio.rfdiffusion3_input import prepare_request
        try:
            prepare_request(parameters)
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id in {"design.rfd4_proteina", "design.rfd4_proteina_cuda", "design.rfd4_proteina_engine_cuda"}:
        from tempfile import TemporaryDirectory
        from mn_molecular_design_studio.rfd4_proteina_input import prepare_request, validate_campaign_inputs, TASKS
        try:
            if spec.workflow_id != "design.rfd4_proteina":
                from mn_molecular_design_studio.engine.workflow_engine.workflows.rfd4_proteina_cuda import validate_options
                parameters["options"] = validate_options(parameters, refold=spec.workflow_id == "design.rfd4_proteina_cuda")
            if campaign and campaign.get("enabled"):
                validate_campaign_inputs(parameters)
            if _schema_only_paths.get():
                task = parameters.get("task", "protein_binder")
                mode = parameters.get("input_mode", "guided_binder")
                if task not in TASKS:
                    raise ValueError("Choose a supported RFDiffusion4-Proteina design task.")
                if mode not in {"guided", "guided_binder", "annotated_cif", "condition_spec", "unconditional"}:
                    raise ValueError("Choose a supported RFDiffusion4-Proteina input method.")
            else:
                with TemporaryDirectory(prefix="studio-rfd4-validate-") as temporary:
                    prepare_request(parameters, run_dir=Path(temporary))
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id in {"refolding.rfd4_proteina", "refolding.rfd4_proteina_cuda"}:
        input_count = sum(bool(parameters.get(key)) for key in ("target_structure", "protein_sequences", "input_files"))
        if not input_count:
            raise AutomationError("Provide protein sequence(s), a structure, or connected input structures.")
        if input_count > 1 and (parameters.get("target_structure") or spec.workflow_id == "refolding.rfd4_proteina_cuda"):
            raise AutomationError("Choose one folding input source.")
    if spec.workflow_id in {"design.rfantibody", "design.rfantibody_mimosa"}:
        from mn_molecular_design_studio.rfantibody_input import validate_request
        try:
            validate_request(parameters, require_files=not _schema_only_paths.get())
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "design.rfpeptides":
        from mn_molecular_design_studio.rfpeptides_input import validate_request
        try:
            validate_request(parameters, require_files=not _schema_only_paths.get())
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "design.peptide_trap":
        from mn_molecular_design_studio import peptide_trap_input
        try:
            params = dict(parameters)
            if params.get("scaffold_ids") is None:
                params["scaffold_ids"] = list(peptide_trap_input.SCAFFOLDS)
            peptide_trap_input.prepare_request(params, require_files=not _schema_only_paths.get())
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "design.kejia_idr":
        from mn_molecular_design_studio import kejia_idr_input
        try:
            kejia_idr_input.prepare_request(parameters, require_files=not _schema_only_paths.get())
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "design.rfdiffusion_beta_pairing":
        from mn_molecular_design_studio import rfdiffusion_beta_pairing_input
        try:
            rfdiffusion_beta_pairing_input.prepare_request(
                parameters, require_files=not _schema_only_paths.get()
            )
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id in {"design.proteina_complexa", "design.proteina_complexa_generate"}:
        from mn_molecular_design_studio.complexa_input import prepare_request
        try:
            prepare_request(parameters | ({"generator_only":True,"search_strategy":"single-pass","replicas":1} if spec.workflow_id.endswith("_generate") else {}))
        except (TypeError, ValueError, OSError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "refolding.af2_design_validation":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.design_validation import validate_af2_design_request
        try:
            validate_af2_design_request(parameters)
        except (TypeError, ValueError) as exc:
            raise AutomationError(str(exc)) from exc
    if spec.workflow_id == "refolding.optimized_prediction":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import validate_prediction_request

        try:
            validate_prediction_request(parameters)
        except (TypeError, ValueError) as exc:
            raise AutomationError(str(exc)) from exc


def _jsonable(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(key): _jsonable(child) for key, child in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_jsonable(child) for child in value]
    return value


def _resolve_target_entries(value: Any, request_file: Path) -> Any:
    if not isinstance(value, list):
        raise AutomationError("target_entries must be a JSON list.")
    normalized = []
    for index, raw_entry in enumerate(value):
        if not isinstance(raw_entry, dict):
            raise AutomationError(f"target_entries[{index}] must be an object.")
        entry = dict(raw_entry)
        if entry.get("target_pdb"):
            entry["target_pdb"] = str(
                _resolve_path(entry["target_pdb"], request_file=request_file, field_name=f"target_entries[{index}].target_pdb")
            )
        normalized.append(entry)
    return normalized


def _validate_refolding_options(
    options: Any,
    request_file: Path,
    *,
    allow_chain_break_options: bool,
) -> None:
    if not isinstance(options, dict):
        raise AutomationError("options must be a JSON object.")
    allowed = _COMMON_REFOLDING_FIELDS | ({"split_chain_breaks", "chain_break_mode"} if allow_chain_break_options else set())
    unknown = sorted(set(options) - allowed)
    if unknown:
        raise AutomationError(f"Unsupported refolding option(s): {', '.join(unknown)}")
    from mn_molecular_design_studio.engine.workflow_engine.workflows.benchmark import run_de_novo_binder_scoring_dataset

    hints = _type_hints(run_de_novo_binder_scoring_dataset)
    signature = inspect.signature(run_de_novo_binder_scoring_dataset)
    for name, value in options.items():
        if name == "split_chain_breaks":
            if type(value) is not bool:
                raise AutomationError("options.split_chain_breaks must be true or false.")
            continue
        if name == "chain_break_mode":
            if value not in {"preserve_original_chain", "split_fragments"}:
                raise AutomationError("options.chain_break_mode must be preserve_original_chain or split_fragments.")
            continue
        parameter = signature.parameters.get(name)
        if parameter is None:
            raise AutomationError(f"Unsupported refolding option: {name}")
        options[name] = _convert(
            value,
            hints.get(name, parameter.annotation),
            request_file=request_file,
            field_name=f"options.{name}",
        )


def _direct_result(spec: WorkflowSpec, function, parameters: dict[str, Any]) -> tuple[Path, dict[str, Any]]:
    if spec.mode == "target_prepare":
        run_dir = Path(function(**parameters))
        return run_dir, {}
    if spec.mode == "enqueue":
        run_dir = Path(function(**parameters))
        return run_dir, {}
    if spec.mode == "target_refolding_evaluation":
        options = dict(parameters.pop("options", {}) or {})
        source_run_dir, evaluation_run_dir = function(**parameters, **options)
        evaluation_run_dir = Path(evaluation_run_dir)
        return evaluation_run_dir, {"target_candidate_set_run_dir": str(source_run_dir)}
    if spec.mode == "sequence_pipeline":
        run_dir = Path(function(**parameters))
        return run_dir, {}
    if spec.mode == "candidate_refolding":
        options = dict(parameters.pop("options", {}) or {})
        run_dir = Path(function(**parameters, **options, task_group="benchmark"))
        return run_dir, {}
    result = function(**parameters)
    if isinstance(result, (tuple, list)):
        paths = [Path(item) for item in result if isinstance(item, (str, Path))]
        if not paths:
            raise AutomationError(f"Workflow {spec.workflow_id} did not return a run directory.")
        return paths[-1], {"related_run_dirs": [str(path) for path in paths[:-1]]}
    if not isinstance(result, (str, Path)):
        raise AutomationError(f"Workflow {spec.workflow_id} did not return a run directory.")
    return Path(result), {}


def _prepare_selection(spec, payload, request_path):
    """Validate every selected input, then prefer the tool's native batch API."""
    from mn_molecular_design_studio.logical_runs import context_tags
    context_tags(payload.get("run_context"))
    from mn_molecular_design_studio.batching import parameter_items, coalesce_prediction_parameters
    try:
        selected = parameter_items(payload.get("parameters", {}))
    except ValueError as exc:
        raise AutomationError(str(exc)) from exc
    if len(selected) > 1 and spec.mode != "queued":
        raise AutomationError(f"{spec.workflow_id} uses native selection inputs; pass its collection in one parameters object.")
    cpu, gpu = _validate_resources(payload.get("resources"))
    from mn_molecular_design_studio.quality_tools import default_cpu_workers, uses_parallel_cpu

    parallel = uses_parallel_cpu(spec.workflow_id)
    normalized = []
    worker_requests = []
    for item in selected:
        parameters, function = _validate_generic_parameters(spec, item, request_path, source_job=payload.get("source_job"))
        parameters = _resolve_source_job(parameters, payload.get("source_job"), function, spec)
        requested_cpu = cpu
        if parallel and requested_cpu is None:
            requested_cpu = parameters.get("cpu_cores") or parameters.get("nprocs") or parameters.get("workers")
            if requested_cpu is None:
                requested_cpu = 1 if parameters.get("selected_structure_path") else default_cpu_workers(spec.workflow_id)
            worker_requests.append(requested_cpu)
        _apply_resource_parameters(spec, function, parameters, cpu_cores=requested_cpu, gpu_device=gpu)
        if spec.workflow_id == "ligand.md.analysis":
            from mn_molecular_design_studio.md_pipeline import md_analysis_cpu_cores

            parameters["cpu_cores"] = md_analysis_cpu_cores(parameters.get("cpu_cores"))
        _validate_workflow_inputs(spec, parameters)
        normalized.append(parameters)
    if spec.workflow_id == "ligand.md.analysis":
        cpu = max(parameters["cpu_cores"] for parameters in normalized)
    elif worker_requests:
        cpu = max(worker_requests)
    merged = coalesce_prediction_parameters(spec.workflow_id, normalized)
    if merged is not None:
        _validate_workflow_inputs(spec, merged)
        return merged, function, cpu, gpu
    if len(normalized) == 1:
        return normalized[0], function, cpu, gpu
    signature = inspect.signature(function).parameters
    from mn_molecular_design_studio.engine.workflow_engine.core.workflow_queue import _nested_cpu_thread_requests
    default_cpu_parameter = signature.get("cpu_cores") or signature.get("cpu_threads")
    default_cpu = default_cpu_parameter.default if default_cpu_parameter is not None else 4
    cores = [item.get("cpu_cores") or item.get("cpu_threads") or
             max(_nested_cpu_thread_requests(item), default=default_cpu) for item in normalized]
    cpu = cpu or max((int(value) for value in cores if value is not None and value is not inspect.Parameter.empty), default=4)
    if gpu is None:
        from mn_molecular_design_studio.engine.workflow_engine.core.jobs import _queue_resource_for
        default = signature["gpu_device"].default if "gpu_device" in signature else ("all" if _queue_resource_for(spec.tool, selected[0]) else "none")
        devices = {str(item.get("gpu_device", default)) for item in normalized}
        if len(devices) > 1:
            raise AutomationError("Selected inputs must share one GPU allocation; set resources.gpu_device for the batch.")
        gpu = devices.pop()
    return normalized, function, cpu, gpu


def submit_workflow_request(request_file: str | Path, *, defer_dispatch: bool = False) -> dict[str, Any]:
    # Admission requirements must be recorded before spawn_worker_for_run;
    # changing metadata after submission races the scheduler's first claim.
    from mn_molecular_design_studio.engine.workflow_engine.core.workflow_queue import execution_resources
    request_path = Path(request_file).expanduser().resolve()
    try:
        payload = json.loads(request_path.read_text())
    except (OSError, ValueError) as exc:
        raise AutomationError(f'Could not read workflow request JSON {request_path}: {exc}') from exc
    if not isinstance(payload, dict):
        raise AutomationError('Workflow request must be a JSON object.')
    _validate_resources(payload.get('resources'))
    from mn_molecular_design_studio.logical_runs import context_tags
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import submission_tags
    from mn_molecular_design_studio.job_dependencies import projected_references
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import runs_root
    tags = context_tags(payload.get('run_context'))
    references = projected_references({}, payload, root=runs_root().resolve())
    if references:
        tags['dependency_refs'] = references
    with execution_resources(payload.get('resources')), submission_tags(**tags):
        return _submit_workflow_request(request_path, defer_dispatch=defer_dispatch)


def _submit_workflow_request(request_file: str | Path, *, defer_dispatch: bool = False) -> dict[str, Any]:
    """Validate and submit one allowlisted workflow request."""
    request_path = Path(request_file).expanduser().resolve()
    try:
        payload = json.loads(request_path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise AutomationError(f"Could not read workflow request JSON {request_path}: {exc}") from exc
    if not isinstance(payload, dict):
        raise AutomationError("Workflow request must be a JSON object.")
    allowed_fields = {"schema_version", "workflow", "parameters", "resources", "source_job", "priority", "database_collection_policy", "run_context"}
    unknown = sorted(set(payload) - allowed_fields)
    if unknown:
        raise AutomationError(f"Unsupported workflow request field(s): {', '.join(unknown)}")
    if type(payload.get("schema_version")) is not int or payload["schema_version"] != WORKFLOW_SCHEMA_VERSION:
        raise AutomationError(f"schema_version must be {WORKFLOW_SCHEMA_VERSION}.")
    priority = _request_priority(payload)
    workflow_id = payload.get("workflow")
    if not isinstance(workflow_id, str) or workflow_id not in WORKFLOWS:
        raise AutomationError(f"Unknown workflow '{workflow_id}'. Use 'workflow list' to see supported IDs.")
    spec = WORKFLOWS[workflow_id]
    parameters, function, cpu_cores, resource_gpu = _prepare_selection(spec, payload, request_path)

    from mn_molecular_design_studio.collection_policy import collection_scope, default_policy_for_workflow, validate_policy
    items = parameters if isinstance(parameters, list) else [parameters]
    import_parameter = inspect.signature(function).parameters.get("import_to_database")
    default_import = (
        import_parameter.default
        if import_parameter and import_parameter.default is not inspect.Parameter.empty
        else True
    )
    if type(default_import) is not bool:
        default_import = True
    # Batch parents are created before their children run, so resolve each
    # child's effective choice here rather than reading only supplied JSON.
    effective_import_choices = [item.get("import_to_database", default_import) for item in items]
    if any(type(choice) is not bool for choice in effective_import_choices):
        raise AutomationError("Import into Database must be true or false.")
    external_only = workflow_id in {"library.prepare", "library.centroids", "library.seed_dock"} or any(
        choice is False for choice in effective_import_choices)
    requested_collection_policy = validate_policy(
        payload.get("database_collection_policy", default_policy_for_workflow(workflow_id))
    )
    collection_mode = ("manual" if external_only and requested_collection_policy == "automatic"
                       else requested_collection_policy)
    with submission_priority(priority), collection_scope(collection_mode):
        if isinstance(parameters, list):
            from mn_molecular_design_studio.engine.workflow_engine.workflows.input_batch import run_input_batch
            run_dir = enqueue_workflow_call(
                run_input_batch, task_group=spec.task_group, tool=spec.tool, job_type=spec.job_type,
                kwargs={"workflow_id": workflow_id, "items": parameters, "cpu_cores": cpu_cores,
                        "gpu_device": resource_gpu, "job_name": parameters[0].get("job_name") or "Selected inputs"},
                cpu_cores=cpu_cores, gpu_device=resource_gpu, dispatch=not defer_dispatch,
            )
            related = {}
        elif spec.mode != "queued":
            if defer_dispatch and spec.workflow_id == "design.bindcraft2":
                # The graph must persist the child lineage before BindCraft's
                # worker can inspect the shared campaign scope.
                parameters = {**parameters, "dispatch_worker": False}
            run_dir, related = _direct_result(spec, function, parameters)
            if spec.mode in {"target_prepare", "target_refolding_evaluation", "sequence_pipeline", "candidate_refolding", "enqueue"}:
                _apply_custom_resource_request(run_dir, cpu_cores=cpu_cores, gpu_device=resource_gpu)
                if not defer_dispatch:
                    spawn_worker_for_run(run_dir)
        else:
            run_dir = enqueue_workflow_call(
                function,
                task_group=spec.task_group,
                tool=spec.tool,
                job_type=spec.job_type,
                kwargs=parameters,
                cpu_cores=cpu_cores,
                gpu_device=resource_gpu,
                dispatch=not defer_dispatch,
            )
            related = {}
    return {"workflow": workflow_id, "job": job_reference(run_dir), **related}


def _apply_custom_resource_request(
    run_dir: Path,
    *,
    cpu_cores: int | None,
    gpu_device: str | None,
) -> None:
    if cpu_cores is None and gpu_device is None:
        return
    from mn_molecular_design_studio.engine.workflow_engine.core.gpu import gpu_queue_resource
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json, write_json

    metadata_path = run_dir / "metadata.json"
    metadata = read_json(metadata_path)
    if cpu_cores is not None:
        resource_request = metadata.get("resource_request") if isinstance(metadata.get("resource_request"), dict) else {}
        resource_request["cpu_cores"] = cpu_cores
        metadata["resource_request"] = resource_request
    if gpu_device is not None:
        queue_resource = gpu_queue_resource(gpu_device)
        if queue_resource:
            metadata["queue_resource"] = queue_resource
        else:
            metadata.pop("queue_resource", None)
    write_json(metadata_path, metadata)


def validate_workflow_request(request_file: str | Path) -> dict[str, Any]:
    """Validate a workflow request without making a job or starting a worker."""
    request_path = Path(request_file).expanduser().resolve()
    try:
        payload = json.loads(request_path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise AutomationError(f"Could not read workflow request JSON {request_path}: {exc}") from exc
    if not isinstance(payload, dict):
        raise AutomationError("Workflow request must be a JSON object.")
    if type(payload.get("schema_version")) is not int or payload["schema_version"] != WORKFLOW_SCHEMA_VERSION:
        raise AutomationError(f"schema_version must be {WORKFLOW_SCHEMA_VERSION}.")
    workflow_id = payload.get("workflow")
    if not isinstance(workflow_id, str) or workflow_id not in WORKFLOWS:
        raise AutomationError(f"Unknown workflow '{workflow_id}'. Use 'workflow list' to see supported IDs.")
    spec = WORKFLOWS[workflow_id]
    allowed_fields = {"schema_version", "workflow", "parameters", "resources", "source_job", "priority", "database_collection_policy", "run_context"}
    unknown = sorted(set(payload) - allowed_fields)
    if unknown:
        raise AutomationError(f"Unsupported workflow request field(s): {', '.join(unknown)}")
    from mn_molecular_design_studio.collection_policy import default_policy_for_workflow, validate_policy
    validate_policy(payload.get("database_collection_policy", default_policy_for_workflow(workflow_id)))
    priority = _request_priority(payload)
    parameters, function, cpu_cores, gpu_device = _prepare_selection(spec, payload, request_path)
    return {
        "valid": True,
        "schema_version": WORKFLOW_SCHEMA_VERSION,
        "workflow": workflow_id,
        "priority": priority,
        "parameters": _jsonable(parameters),
        "resources": {key: value for key, value in (
            ("cpu_cores", cpu_cores), ("gpu_device", gpu_device),
            ("gpu_count", (payload.get("resources") or {}).get("gpu_count")),
        ) if value is not None},
    }
