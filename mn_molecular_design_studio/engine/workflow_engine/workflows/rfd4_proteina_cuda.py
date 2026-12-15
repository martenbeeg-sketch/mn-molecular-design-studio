"""Studio integration for LocalFold's native RFD4-Proteina CUDA executable."""
from __future__ import annotations

import json
import math
import secrets
import traceback
from pathlib import Path

from mn_molecular_design_studio import molecule_imports, rfd4_proteina_input as inputs
from mn_molecular_design_studio.cache_provenance import file_digest
from mn_molecular_design_studio.design_validation import protein_chains, read_structure, sequence
from mn_molecular_design_studio.engine.workflow_engine.core.candidates import write_candidates
from mn_molecular_design_studio.engine.workflow_engine.core.docker_runner import run_docker_job
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import create_job, finish_job, update_status, write_json
from mn_molecular_design_studio.engine.workflow_engine.core.manifests import load_manifest
from mn_molecular_design_studio.engine.workflow_engine.runtime import reference_root
from mn_molecular_design_studio.rfd4_representations import SCHEMA as REPRESENTATION_SCHEMA

from .rfd4_oracle import OpenFold3Bridge
from .rfd4_proteina import InputMode, Task, local_path, normalize_outputs, sequence_structure
from .rfd4_proteina_prepare import preparation_invocation
from .rfd4_refold_evidence import retain_model_pair

TOOL = "rfd4_proteina_cuda"
SOURCE_REVISION = "1063c96361a3f01bae8139e7cb04099545cca011"
CACHE_PATH = "localfold-cuda/1063c96/rfd4p"


def validate_options(parameters, *, refold):
    task = parameters.get("task", "protein_binder")
    if task in inputs.CUDA_TASKS_EXCLUDED:
        raise ValueError(f"{inputs.TASKS[task]} is available in the original RFD4-Proteina workflow.")
    options = dict(inputs.validate_options(parameters))
    unsupported = (
        "apo", "energy", "developability", "cluster", "save_trajectory", "native_phase_timing",
        "interface_error_limit", "binder_rmsd_limit", "refold_backbone_rmsd_limit", "motif_rmsd_limit",
    )
    if (any(options.get(name) for name in unsupported)
            or options.get("reward_search", "Off") != "Off"
            or options.get("refold", refold) != refold
            or options.get("folding_engine", "openfold3_jax") != "openfold3_jax"):
        raise ValueError("This CUDA entry uses its fixed OpenFold3 mode and native generation metrics. Use the original RFD4 workflow for additional evaluation settings.")
    return {**options, "refold": refold}


def _container_path(run_dir, path):
    return "/work/" + path.relative_to(run_dir).as_posix()


def _generation_spec(parameters, prepared_path):
    task, options = parameters["task"], parameters["options"]
    effort = {"Fast": "low", "Balanced": "medium", "Thorough": "high"}[options.get("sampling_effort", "Balanced")]
    shape = "midpeak" if task in {"enzyme", "small_molecule_binder"} else "front_loaded"
    operation = options.get("operation", "diversify")
    if (task == "dna_binder" and effort == "high") or (task == "existing_structure" and operation == "inverse_folding"):
        shape = "flat"
    tags = ["structure_prediction" if task == "existing_structure" and operation == "structure_prediction" else "design"]
    if parameters.get("hotspots"):
        tags.append("hotspot_conditioning")
    if options.get("unindex_motif"):
        tags.append("unindexed")
    if task in {"motif_scaffolding", "enzyme"}:
        tags.append("3d_coordinate_conditioning")
    spec = {"input": prepared_path, "input_as_annotated_cif": True, "specMode": False,
            "nsteps": parameters["nsteps"], "recycleSchedule": effort + "/" + shape, "metrics_tags": tags,
            "sampling": {}}
    for modality, prefix, k, sigma in (("bb_ca", "backbone", 16., 3.), ("local_latents", "latent", 4., 12.)):
        settings = {"simulation_step_params": {"sc_scale_noise": options.get(prefix + "_noise", 1.),
                    "tsr_k": options.get(prefix + "_tsr_k", k), "tsr_sigma": options.get(prefix + "_tsr_sigma", sigma)}}
        if options.get("deterministic"):
            settings["gt"] = {"mode": "ode"}
        spec["sampling"][modality] = settings
    if task == "existing_structure" and operation == "diversify":
        if options.get("noise_mode") == "levels":
            spec.update(partialTBackbone=options.get("backbone_level", .8), partialTLatent=options.get("sequence_level", .8))
        else:
            spec["partialTrajectoryFractionSteps"] = options.get("noise_fraction", .3)
    if task == "existing_structure" and operation == "inverse_folding":
        spec["inverseFolding"] = True
    return spec


def _components(path):
    return molecule_imports.parse_structure(path.read_bytes(), path.name, include_ligands=True)[0]["components"]


def _collect_design(run_dir, output, origin, report, *, seed):
    components = _components(output)
    sequences = {row["chain"]: row.get("sequence", "") for row in components}
    designed = origin["designed_chains"]
    targets = origin["target_chains"]
    if not designed or set(designed + targets) != set(sequences):
        raise ValueError(f"CUDA output {output.name} changed the prepared chain inventory.")
    metrics = {key: value for key, value in report["metrics"].items()
               if isinstance(value, (int, float)) and math.isfinite(value)}
    metrics["pre_oracle_pass"] = report["preOracle"]["pass"]
    return {"structure": _container_path(run_dir, output), "source_candidate": origin.get("source_candidate"),
            "designed_chains": designed, "target_chains": targets, "sequences": sequences,
            "residue_count": sum(1 for _ in read_structure(output).get_residues()),
            "metrics": metrics, "seed": seed}


def _refold(run_dir, root, candidates, designs, parameters):
    import gemmi

    entries = []
    for candidate, design in zip(candidates, designs, strict=True):
        source = Path(candidate["complex_pdb"])
        folder = root / "openfold3" / candidate["candidate_id"]
        folder.mkdir(parents=True)
        structure = gemmi.read_structure(str(source))
        structure.setup_entities()
        # OpenFold3 requires finite B-factors. Use the same placeholder that
        # older Gemmi releases wrote for missing values in CUDA output.
        for model in structure:
            for site in model.all():
                if not math.isfinite(site.atom.b_iso):
                    site.atom.b_iso = 50.0
        oracle_input = folder / "input.cif"
        structure.make_mmcif_document().write_file(str(oracle_input))
        chains = [row["chain"] for row in _components(source) if row["type"] == "protein"]
        empty_msa = dict.fromkeys(chains, "")
        entries.append({"name": candidate["candidate_id"], "cif": _container_path(run_dir, oracle_input),
                        "output_dir": _container_path(run_dir, folder), "seed": design["seed"],
                        "paired_msa": empty_msa, "unpaired_msa": empty_msa})
    manifest_path = root / "openfold3_inputs.json"
    write_json(manifest_path, entries)
    with OpenFold3Bridge(run_dir, parameters["gpu_device"], parameters["cpu_cores"], parameters["options"]) as oracle:
        oracle.fold(_container_path(run_dir, manifest_path))
    for candidate, entry in zip(candidates, entries, strict=True):
        folder = local_path(run_dir, entry["output_dir"])
        model, = folder.glob("*_model.cif")
        generated = Path(candidate["complex_pdb"])
        original = molecule_imports.canonical_components(_components(generated))[0]
        predicted = molecule_imports.canonical_components(_components(model))[0]
        if sorted(original, key=lambda row: row["chain"]) != sorted(predicted, key=lambda row: row["chain"]):
            raise ValueError(f"OpenFold3 changed the molecular identities for {candidate['candidate_id']}.")
        stem = model.stem.removesuffix("_model")
        confidence = folder / f"{stem}_confidences.json"
        summary = folder / f"{stem}_summary_confidences.json"
        evidence = retain_model_pair(model, confidence, model, model, folder / "pae.json")
        model_digest = evidence["oracle_model_sha256"]
        measurements = {key: value for key, value in json.loads(summary.read_text()).items()
                        if isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)}
        candidate["metrics"].update({f"openfold3.{name}": value for name, value in measurements.items()})
        candidate["complex_pdb"] = str(model)
        candidate["binder_pdb"] = None
        candidate["raw_metadata"].update(
            generated_complex_pdb=str(generated), pae_path=evidence["pae_path"],
            confidence_file=str(summary),
            design_representation={"schema": REPRESENTATION_SCHEMA, "role": "refolded_validation",
                                   "oracle": "of3", "generated_path": str(generated),
                                   "generated_sha256": file_digest(generated), "refolded_path": str(model),
                                   "refolded_sha256": model_digest, "oracle_pae": evidence,
                                   "confidence_path": str(summary), "confidence_sha256": file_digest(summary),
                                   "b_factor_interpretation": "plddt_0_100",
                                   "confidence_basis": "Native OpenFold3 model and matching full-confidence output."},
        )


def _run(parameters, *, refold, folding=False):
    params = json.loads(json.dumps(parameters, default=str))
    task = params["task"]
    job_type = ("rfd4_structure_prediction" if folding else
                "rfd4_proteina_cuda_design" if refold else "rfd4_proteina_cuda_engine")
    job = create_job("refolding" if folding else "design", job_type, TOOL,
                     {"target_structure": params["target_structure"], "input_files": params["input_files"]}, params)
    run_dir = job.run_dir
    try:
        params["options"] = validate_options(params, refold=refold)
        if params["seed"] is None:
            params["seed"] = secrets.randbelow(2**32)
        if folding and params.get("protein_sequences"):
            params["target_structure"] = str(sequence_structure(
                params["protein_sequences"], run_dir / "artifacts/sequence_input.cif"))
        prepared = inputs.prepare_request(params, run_dir=run_dir)
        root = prepared["root"]
        manifest = load_manifest(TOOL)
        write_json(run_dir / "parameters.json", {**params, "image": manifest["image"], "upstream_commit": SOURCE_REVISION})
        update_status(run_dir, "preparing", current_phase="Preparing RFD4 conditions")
        prep_manifest, prep_args = preparation_invocation(run_dir, prepared, task)
        if run_docker_job(run_dir, prep_manifest, prep_args, use_host_user=True, working_dir="/work"):
            raise RuntimeError("RFD4 condition preparation failed. See the run logs.")
        inventory = json.loads((root / "prepared_inputs.json").read_text())
        if not inventory:
            raise RuntimeError("RFD4 did not prepare an input.")
        cache = reference_root() / CACHE_PATH
        cache.mkdir(parents=True, exist_ok=True)
        designs = []
        count = params["num_designs"]
        for index, origin in enumerate(inventory):
            folder = root / "output" / f"{index + 1:04d}"
            folder.mkdir(parents=True)
            fixed_sequences = {}
            if folding:
                structure = read_structure(local_path(run_dir, origin["path"]))
                fixed_sequences = {chain: sequence(residues) for chain, residues in protein_chains(structure).items()}
            spec = folder / "job.json"
            write_json(spec, _generation_spec(params, origin["path"]))
            remote = _container_path(run_dir, folder)
            seed = (params["seed"] + index * count) % 2**32
            args = [f"--job={remote}/job.json", f"--out={remote}/design.cif",
                    f"--metrics={remote}/metrics.json", f"--work-dir={remote}/features",
                    f"--designs={count}", f"--seed={seed}", "--weights-dir=/cache/localfold",
                    "--ccd-dir=/cache/localfold/ccd"]
            if run_docker_job(run_dir, manifest, args, gpu_device=params["gpu_device"],
                              extra_mounts=[(cache, "/cache/localfold", False)], use_host_user=True,
                              working_dir="/work", append_logs=True):
                raise RuntimeError("RFD4 CUDA generation failed. See the run logs.")
            for sample in range(count):
                suffix = "" if not sample else f"_{sample + 1}"
                report = json.loads((folder / f"metrics{suffix}.json").read_text())
                output = folder / f"design{suffix}.cif"
                design = _collect_design(run_dir, output, origin, report, seed=(seed + sample) % 2**32)
                if any(design["sequences"].get(chain) != sequence for chain, sequence in fixed_sequences.items()):
                    raise ValueError(f"RFD4 CUDA changed a fixed protein sequence in {output.name}.")
                if not params["options"].get("filter_conditions", True) or report["preOracle"]["pass"]:
                    designs.append(design)
        bundle = cache / "model-rfd4p-int8"
        provenance = {"weights_precision": "int8", "weights_manifest_sha256": file_digest(bundle / "manifest.json")}
        write_json(root / "result_index.json", {"structures": designs, **provenance})
        candidates = normalize_outputs(run_dir, prepared, task, count, source_tool=TOOL,
                                       engine_version="LocalFold RFD4-Proteina CUDA", upstream_commit=SOURCE_REVISION)
        if refold and candidates:
            update_status(run_dir, "running", current_phase="OpenFold3 refolding and PAE")
            _refold(run_dir, root, candidates, designs, params)
        for candidate in candidates:
            candidate["raw_metadata"].update(image=manifest["image"], **provenance)
            if folding:
                candidate["raw_metadata"]["folding_engine"] = TOOL
        normalized = write_candidates(run_dir, TOOL, candidates)
        artifacts = [{"path": str(path), "name": path.name, "type": "rfd4_proteina_output"}
                     for path in root.rglob("*") if path.is_file() and not path.is_relative_to(root / "oracle_runtime")
                     and not any(part.startswith("features") for part in path.relative_to(root).parts)]
        finish_job(run_dir, True, {"outputs": {"artifacts": artifacts, "candidates": normalized},
                   "metrics": {"task": task, "candidate_count": len(normalized), "requested_designs": count,
                               "folding_engine": TOOL if folding else "openfold3_jax" if refold else None, **provenance},
                   "downstream_artifacts": {"candidates_jsonl": "artifacts/normalized_candidates/candidates.jsonl"}})
    except Exception as exc:
        with (run_dir / "stderr.log").open("a") as out:
            out.write(traceback.format_exc())
        finish_job(run_dir, False, {"error": str(exc), "metrics": {"task": task, "error": str(exc)}})
    return run_dir


def run_cuda_design(
    task: Task = "protein_binder", input_mode: InputMode = "guided", target_structure: Path | None = None,
    target_chains: list[str] | None = None, hotspots: str = "", length_min: int = 60, length_max: int = 120,
    condition_spec: str = "", input_files: list[Path] | None = None, num_designs: int = 8, nsteps: int = 60,
    seed: int | None = None, options: dict | None = None, cpu_cores: int = 8,
    gpu_device: str = "0", job_name: str = "rfd4-proteina-cuda",
) -> Path:
    return _run(locals(), refold=True)


def run_cuda_engine(
    task: Task = "protein_binder", input_mode: InputMode = "guided", target_structure: Path | None = None,
    target_chains: list[str] | None = None, hotspots: str = "", length_min: int = 60, length_max: int = 120,
    condition_spec: str = "", input_files: list[Path] | None = None, num_designs: int = 8, nsteps: int = 60,
    seed: int | None = None, options: dict | None = None, cpu_cores: int = 8,
    gpu_device: str = "0", job_name: str = "rfd4-proteina-engine-cuda",
) -> Path:
    return _run(locals(), refold=False)


def run_cuda_structure_prediction(
    target_structure: Path | None = None, protein_sequences: str = "", input_files: list[Path] | None = None,
    target_chains: list[str] | None = None, num_designs: int = 1, nsteps: int = 60, seed: int | None = None,
    options: dict | None = None, cpu_cores: int = 8, gpu_device: str = "0",
    job_name: str = "rfd4-structure-prediction-cuda",
) -> Path:
    """Predict structures with the CUDA model while holding the protein sequences fixed."""
    if sum(map(bool, (target_structure, protein_sequences, input_files))) != 1:
        raise ValueError("Choose one folding input: protein sequence(s), a structure, or connected input structures.")
    parameters = dict(locals())
    settings = {**(options or {}), "operation": "structure_prediction", "refold": False, "filter_conditions": False}
    if target_chains:
        settings["design_chains"] = target_chains
    parameters.update(task="existing_structure", input_mode="guided", options=settings)
    return _run(parameters, refold=False, folding=True)
