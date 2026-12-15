"""Public QC tool contracts shared by tiles, scheduling, and pipeline nodes."""
TOOLS = {
    "sequence_qc": {"name": "Sequence Composition", "image": "mn-protein-qc:1.0.0", "kind": "sequence", "metrics": ["qc_sequence_length", "qc_sequence_pi", "qc_sequence_gravy"]},
    "proteinsol": {"name": "Protein-Sol", "image": "mn-proteinsol:1.0.0", "kind": "sequence", "metrics": ["proteinsol_scaled_solubility"]},
    "biotite_interface": {"name": "Biotite Interface", "image": "mn-protein-qc:1.0.0", "kind": "interface", "metrics": ["qc_interface_contact_pairs"]},
    "sequence_clustering": {"name": "Sequence Clustering", "image": "mn-protein-qc:1.0.0", "kind": "sequence", "cohort": True, "metrics": ["diversity_cluster"]},
    "interface_clustering": {"name": "Interface Clustering", "image": "mn-protein-qc:1.0.0", "kind": "interface", "cohort": True, "metrics": ["diversity_cluster"]},
    "foldseek": {"name": "Foldseek", "image": "mn-foldseek:10-941cd33-qc1", "kind": "structure", "cohort": True, "metrics": ["diversity_cluster"]},
    "pep_patch": {"name": "PEP-Patch", "image": "mn-pep-patch:65da35b-qc1", "kind": "structure", "metrics": ["peppatch_total_area"]},
    "esm1v_score": {"name": "ESM-1v Scoring", "image": "mn-esm-if1-opt:2.0.1-2b369911", "kind": "sequence", "gpu": True,
        "references": ["esm_models/esm1v_t33_650M_UR90S_" + str(i) + ".pt" for i in range(1, 6)], "metrics": ["esm1v_native_probability"]},
    "esmif_score": {"name": "ESM-IF1 Scoring", "image": "mn-esm-if1-opt:2.0.1-2b369911", "kind": "structure", "gpu": True,
        "references": ["esm_models/esm_if1_gvp4_t16_142M_UR50.pt"], "metrics": ["esmif_native_log_likelihood"]},
    "native_ligand_interactions": {
        "name": "Native Ligand Interactions", "image": "mn-md:cu128", "kind": "ligand",
        "metrics": ["native_ligand_contact_residues"],
    },
    "rosetta_fastrelax": {
        "name": "Rosetta FastRelax · ligand pose", "image": "mn-openvs:local", "kind": "ligand",
        "python": "/opt/conda/envs/openvs/bin/python",
        "metrics": ["rosetta_fastrelax_total_reu", "rosetta_ligand_interface_reu",
                    "rosetta_fastrelax_ligand_rmsd_angstrom", "rosetta_fastrelax_backbone_max_shift_angstrom"],
    },
    "docked_pose_assess": {"name": "Assess docked poses on workers", "image": "mn-openvs:local", "kind": "ligand",
                           "metrics": ["shortlist_status", "rosetta_ligand_interface_reu"]},
    "plip": {"name": "PLIP", "image": "mn-plip:latest", "kind": "ligand", "metrics": ["plip_interaction_count"]},
    "pandamap": {"name": "PandaMap", "image": "mn-pandamap:0007347", "kind": "ligand", "metrics": ["pandamap_interaction_count"]},
    "posebusters": {"name": "PoseBusters", "image": "mn-posebusters:1a5f26a", "kind": "ligand", "metrics": ["posebusters_passed_all"]},
    "pharmit_pose_match": {
        "name": "Pharmit pose match", "image": "mn-pharmit:1.0-cpu", "kind": "ligand",
        "metrics": ["pharmit_fraction_matched", "pharmit_all_features_matched"],
    },
    "ligand_pose_assessment": {
        "name": "Ligand Pose Assessment", "image": "mn-ligand-pose-assessment:openvs2", "kind": "ligand",
        "metrics": ["rosetta_buried_unsatisfied_polar_atoms", "rdkit_etkdg_max_torsion_penalty"],
        "description": "Report buried unsatisfied polar atoms and optional RDKit torsion penalties for selected poses.",
    },
}

WORKFLOWS = {"analysis." + key: value for key, value in TOOLS.items()}


def uses_parallel_cpu(workflow):
    if workflow in {
        "analysis.ipsae", "analysis.rosetta", "analysis.binderscope", "analysis.foldseek",
        "ligand.docking.vina", "ligand.docking.autodock_gpu", "ligand.docking.gnina",
        "ligand.docking.unidock_pro", "ligand.docking.rosetta_ligand",
        "ligand.docking.unidock_pro_assessment", "ligand.docking.redock_assess",
        "ligand.md.analysis", "ligand.md.opengbsa",
        "library.prepare", "library.centroids", "library.seed_dock",
    }:
        return True
    profile = WORKFLOWS.get(workflow)
    return bool(profile and not profile.get("gpu") and not profile.get("cohort"))


def default_cpu_workers(workflow):
    from mn_molecular_design_studio.workspace import parallel_cpu_workers

    workers = parallel_cpu_workers()
    return min(workers, 64) if workflow == "analysis.binderscope" else workers
