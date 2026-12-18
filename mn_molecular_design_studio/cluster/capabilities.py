from __future__ import annotations

import hashlib
import inspect
import json
import subprocess
from pathlib import Path


def code_revision():
    root = Path(__file__).resolve().parents[1]
    digest = hashlib.sha256()
    sources = [*root.rglob("*.py"), *root.glob("native/*.cpp")]
    for path in sorted(sources):
        digest.update(path.relative_to(root).as_posix().encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def images():
    try:
        result = subprocess.run(["docker", "image", "ls", "--format", "{{.Repository}}:{{.Tag}}"], capture_output=True, text=True, timeout=10, check=True)
        tags = sorted({line.strip() for line in result.stdout.splitlines() if line.strip() and "<none>" not in line})
        inventory = {}
        # Docker's image ID is a config digest with the classic image store and
        # a manifest digest with the containerd image store. Inspect the image
        # contents instead so equivalent images compare equally across hosts.
        for start in range(0, len(tags), 32):
            batch = tags[start:start + 32]
            inspected = subprocess.run(
                ["docker", "image", "inspect", "--format", "{{json .}}", *batch],
                capture_output=True, text=True, timeout=20, check=True,
            )
            rows = [json.loads(line) for line in inspected.stdout.splitlines() if line.strip()]
            for requested, image in zip(batch, rows):
                fingerprint = image_content_fingerprint(image)
                if not fingerprint:
                    continue
                for tag in image.get("RepoTags") or [requested]:
                    if tag and "<none>" not in tag:
                        inventory[tag] = fingerprint
        return inventory
    except (OSError, subprocess.SubprocessError, ValueError):
        return {}


def image_content_fingerprint(image):
    """Return a portable identity for an image's executable contents."""
    stable = {
        "os": image.get("Os"),
        "architecture": image.get("Architecture"),
        "variant": image.get("Variant"),
        "os_version": image.get("OsVersion"),
        "config": image.get("Config"),
        "rootfs": image.get("RootFS"),
    }
    if not isinstance(stable["config"], dict) or not isinstance(stable["rootfs"], dict):
        return ""
    encoded = json.dumps(stable, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return "sha256:" + hashlib.sha256(encoded.encode("utf-8")).hexdigest()


def reference_inventory(probes=()):
    from mn_molecular_design_studio.runtime import reference_root
    root = reference_root()
    result = {}
    # Probe named resources rather than repeatedly walking large model databases.
    paths = list(root.iterdir()) if root.is_dir() else []
    paths.extend(root / str(p) for p in probes if not Path(str(p)).is_absolute() and ".." not in Path(str(p)).parts)
    for path in paths:
        try:
            if path.is_file() and path.stat().st_size:
                result[path.relative_to(root).as_posix()] = path.stat().st_size
            elif path.is_dir() and next(path.iterdir(), None) is not None:
                result[path.relative_to(root).as_posix()] = True
        except OSError:
            continue
    return result


def resources():
    from mn_molecular_design_studio.engine.workflow_engine.core.central_scheduler import _client
    try:
        raw = _client(timeout=3).resources()
        reservations = raw.get("reservations", [])
        details = gpu_details()
        raw["gpus"] = [{**g, **details.get(str(g["gpu_id"]), {})} for g in raw.get("gpus", [])]
        busy = {str(i) for r in reservations for i in r.get("gpu_devices", [])}
        return True, {"cpu_free": max(0, raw.get("cpu_pool_capacity", 0) - sum(int(r.get("cpu_threads", 0)) for r in reservations)),
                      "cpu_total": raw.get("cpu_pool_capacity", 0), "ram_available_gb": max(0, raw.get("ram_available_gb", 0) - sum(float(r.get("ram_gb", 0)) for r in reservations)),
                      "scratch_free_gb": max(0, raw.get("scratch_free_gb", 0) - sum(float(r.get("scratch_gb", 0)) for r in reservations)),
                      "free_gpus": [g for g in raw.get("gpus", []) if str(g["gpu_id"]) not in busy],
                      "gpus": raw.get("gpus", []), "reservations": len(reservations)}
    except Exception:
        return False, {}


def requirements(payload, *, references=(), installed_images=None):
    from mn_molecular_design_studio.cofolding_msa import colabfold_image, normalize_msa_source
    from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import WORKFLOWS
    from mn_molecular_design_studio.engine.workflow_engine.workflows.detection import SURFACE_METHODS, SURFACE_REQUIRED_REFERENCES
    from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import (
        ENGINE_PROFILES, allow_colabfold_msa, prediction_engine_options,
    )
    from mn_molecular_design_studio.runtime import reference_root
    import yaml
    needed_images, needed_refs = set(), set(references)
    images_by_workstation = {}
    workflows = []
    if payload.get("graph"):
        from mn_molecular_design_studio.pipeline_graph import (
            NODE_CATALOG, OPTIMIZED_PREDICTION_NODE_ENGINES, RFD4_ORIGINAL_DESIGN_NODES, rfd4_node_options,
        )
        for node in payload["graph"]["nodes"]:
            kind = node["data"]["kind"]
            spec = NODE_CATALOG[kind]
            if spec.get("workflow"):
                parameters = node["data"].get("params", {})
                parameters = parameters.get("workflow_parameters", parameters)
                if kind in RFD4_ORIGINAL_DESIGN_NODES:
                    parameters = {**parameters, "options": rfd4_node_options(kind, parameters.get("options_json", "{}"))}
                engine = OPTIMIZED_PREDICTION_NODE_ENGINES.get(kind)
                profile = ENGINE_PROFILES.get(engine, {})
                if profile.get("native_cuda_model"):
                    parameters = {**parameters, "engine": engine}
                    if profile.get("supports_msa"):
                        parameters["engine_options"] = {
                            "use_msa": parameters.get("target_use_msa", parameters.get("use_target_msa", True)),
                        }
                workflows.append((spec["workflow"], parameters))
    else:
        from mn_molecular_design_studio.batching import parameter_items
        workflows.extend((payload["workflow"], item) for item in parameter_items(payload.get("parameters", {})))
    cpu_only = True
    minimum_gpus = 0
    for workflow, p in workflows:
        if workflow not in WORKFLOWS:
            raise ValueError(f"Unknown workflow: {workflow}")
        spec = WORKFLOWS[workflow]
        manifest_tools = SURFACE_METHODS if workflow == "detection.surface_analysis" else (spec.tool,)
        if workflow == "ligand.docking.redock_assess":
            from mn_molecular_design_studio.engine.workflow_engine.workflows.pose_redocking import ENGINE_WORKFLOWS
            from mn_molecular_design_studio.quality_tools import TOOLS as quality_tools

            engine = p["engine"]
            native = requirements({"workflow": ENGINE_WORKFLOWS[engine], "parameters": {
                "engine": engine, "gpu_device": p.get("gpu_device", "auto"),
            }}, installed_images=installed_images)
            needed_images.update(native["images"])
            needed_images.update(quality_tools[name]["image"] for name in
                                 ("rosetta_fastrelax", "posebusters", "native_ligand_interactions", "pharmit_pose_match"))
            needed_refs.update(native["references"])
            cpu_only = cpu_only and engine == "rosetta_ligand"
            continue
        if workflow == "ligand.docking.unidock_pro_assessment":
            from mn_molecular_design_studio.engine.workflow_engine.core.manifests import load_manifest
            from mn_molecular_design_studio.engine.workflow_engine.workflows.docking_assessment import verified_image_pins
            from mn_molecular_design_studio.quality_tools import TOOLS as quality_tools

            pins = verified_image_pins(p.get("docking_image_pins"))
            if pins:
                tag = load_manifest("unidock_pro")["image"]
                variant_images = {node: {tag: value} for node, value in pins.items()}
                if images_by_workstation and images_by_workstation != variant_images:
                    raise ValueError("Combined Hybrid docking steps must use the same workstation image pins.")
                images_by_workstation = variant_images
            manifest_tools = ("unidock_pro",)
            needed_images.update(quality_tools[name]["image"] for name in
                                 ("rosetta_fastrelax", "posebusters", "native_ligand_interactions", "pharmit_pose_match"))
        if workflow in {"design.rfd4_proteina", "refolding.rfd4_proteina"}:
            # RFD4 chooses its image by task below.
            manifest_tools = ()
        if workflow in {"design.boltzgen", "design.boltzgen_generator", "design.boltzgen_mimosa"}:
            if str(p.get("mimosa_condition", "unconstrained")).strip().lower() == "unconstrained":
                manifest_tools = ("boltzgen",)
            else:
                from mn_molecular_design_studio.engine.workflow_engine.workflows.design import MIMOSA_BOLTZGEN_IMAGE

                manifest_tools = ()
                needed_images.add(MIMOSA_BOLTZGEN_IMAGE)
        if workflow.startswith("ligand.generation."):
            from mn_molecular_design_studio.engine.workflow_engine.workflows.ligand_tools import generation_required_references

            generator = workflow.removeprefix("ligand.generation.")
            manifest_tools = (generator,)
            needed_refs.update(generation_required_references(
                generator, pharmacophore_conditioned=bool(p.get("pharmacophore_json")),
            ))
        for tool in manifest_tools:
            manifest_path = Path(__file__).resolve().parents[1] / "engine/workflow_engine/manifests" / (tool + ".yaml")
            if manifest_path.exists():
                manifest = yaml.safe_load(manifest_path.read_text())
                if manifest.get("image"):
                    needed_images.add(manifest["image"])
                cpu_only = cpu_only and not manifest.get("gpu", False)
            needed_refs.update(SURFACE_REQUIRED_REFERENCES.get(tool, ()))
        from mn_molecular_design_studio.rfd4_proteina_input import CUDA_FOLDING_WORKFLOW, CUDA_WORKFLOWS, IMAGE as RFD4_IMAGE
        if workflow in CUDA_WORKFLOWS:
            needed_images.add(RFD4_IMAGE)
            if workflow == CUDA_FOLDING_WORKFLOW:
                from mn_molecular_design_studio.engine.workflow_engine.workflows.rfd4_proteina_cuda import CACHE_PATH

                needed_refs.add(CACHE_PATH + "/model-rfd4p-int8/manifest.json")
            if workflow == "design.rfd4_proteina_cuda":
                from mn_molecular_design_studio.engine.workflow_engine.workflows.rfd4_oracle import ORACLE_IMAGE, model_bundle
                needed_images.add(ORACLE_IMAGE)
                weights = model_bundle() / "openfold3/weights"
                needed_refs.update((weights / name).relative_to(reference_root()).as_posix()
                                   for name in ("of3_ported_weights.bin.zst", "of3_ported_weights.provenance.json"))
        if workflow == "simulation.bioemu2_cuda":
            from mn_molecular_design_studio.engine.workflow_engine.workflows.bioemu2_cuda import required_references

            needed_refs.update(required_references(p.get("sampler", "edm")))
        if workflow == "refolding.optimized_prediction":
            engine = p.get("engine", "boltz2")
            profile = ENGINE_PROFILES[engine]
            needed_images.add(profile["image"])
            if cuda_model := profile.get("native_cuda_model"):
                from mn_molecular_design_studio.native_cuda_prediction import required_references
                needed_refs.update(required_references(cuda_model))
            options = prediction_engine_options(
                engine, p.get("engine_options"), validation_sources=p.get("validation_sources"),
                validation_mode=p.get("validation_mode"), target_use_msa=p.get("target_use_msa", True),
            )
            if profile.get("supports_msa") and options.get("use_msa", True) and allow_colabfold_msa(engine, options):
                needed_images.add(colabfold_image())
            directories = {"boltz2": "boltz_models", "esmfold": "esm_models", "esmfold2": "biohub-esm", "esmfold2_fast": "biohub-esm",
                           "protenix_v2": "protenix", "protenix_v1": "protenix", "alphafold3": "alphafold3", "openfold3_jax": "openfold3",
                           "af3_torch": "mn-cofolding/af3_torch", "rf3_foundry": "foundry", "chai1": "chai1", "openfold3_ob0": "openfold3",
                           "atlasfold": "atlasfold", "opendde_native": "opendde", "colabfold": "alphafold_models", "boltzgen_fold": "boltzgen-cache"}
            if p.get("engine", "boltz2") in directories:
                needed_refs.add(directories[p.get("engine", "boltz2")])
            if p.get("engine") == "boltz2":
                needed_refs.update("boltz_models/" + name for name in ("boltz2_conf.ckpt", "boltz2_aff.ckpt", "ccd.pkl"))
            elif p.get("engine") == "rf3_foundry":
                needed_refs.add("foundry/rf3_foundry_01_24_latest_remapped.ckpt")
            elif p.get("engine") == "openfold3_ob0":
                needed_refs.add("openfold3/of3-ob-2025-06-30-174k.pt")
            elif engine == "colabfold":
                needed_refs.update(f"mn-cofolding/cache/params/params_model_{index}_multimer_v3.npz"
                                   for index in range(1, 6))
            cpu_only = False
            from mn_molecular_design_studio.engine.workflow_engine.core.gpu import workflow_gpu_count

            minimum_gpus = max(minimum_gpus, workflow_gpu_count(workflow, p))
        elif workflow in {"refolding.af3_jax_cofolding", "refolding.esmfold2_cofolding"}:
            from mn_molecular_design_studio.engine.workflow_engine.workflows.af3_jax_cofolding import AF3_IMAGE
            from mn_molecular_design_studio.engine.workflow_engine.workflows.esmfold2_cofolding import ESMFOLD2_IMAGE

            is_jax = workflow == "refolding.af3_jax_cofolding"
            needed_images.add(AF3_IMAGE if is_jax else ESMFOLD2_IMAGE)
            source = normalize_msa_source(p.get("msa_source", "reference_then_colabfold" if is_jax else "auto"))
            if source == "reference_then_colabfold" or (source == "auto" and p.get("model_variant", "full") != "fast"):
                needed_images.add(colabfold_image())
            cpu_only = False
        elif workflow in {"refolding.openfold3", "refolding.rf3", "refolding.protenix", "refolding.protenix_cli", "refolding.boltzgen_fold"}:
            from mn_molecular_design_studio.engine.workflow_engine.workflows import refolding

            image, model_references = {
                "refolding.openfold3": (refolding.OPENFOLD3_IMAGE, (refolding.OPENFOLD3_REFERENCE,)),
                "refolding.rf3": (refolding.RF3_IMAGE, (refolding.RF3_REFERENCE,)),
                "refolding.protenix": (refolding.PROTENIX_IMAGE, (refolding.PROTENIX_REFERENCE_DIR.name,)),
                "refolding.protenix_cli": (refolding.PROTENIX_CLI_IMAGE, (refolding.PROTENIX_CLI_REFERENCE_DIR.name,)),
                "refolding.boltzgen_fold": (refolding.BOLTZGEN_IMAGE, (
                    "boltzgen-cache/" + refolding.BOLTZGEN_FOLD_CHECKPOINT,
                    "boltzgen-cache/" + refolding.BOLTZGEN_FOLD_MOLDIR,
                )),
            }[workflow]
            needed_images.add(p.get("docker_image") or image)
            if "checkpoint_path" not in p and "reference_dir" not in p:
                needed_refs.update(model_references)
            cpu_only = False
        elif workflow in {"target.prepare", "target.crop"}:
            if p.get("prepare_msa", True):
                needed_images.add(colabfold_image())
        elif workflow == "design.peptide_trap":
            from mn_molecular_design_studio.peptide_trap_input import SCAFFOLDS
            prefix = "peptide-traps/sahtoe-10391229/"
            needed_refs.update({prefix + "source_manifest.json", prefix + "source/design_after_seqthread.xml"})
            needed_refs.update(prefix + "source/pdb_models/" + SCAFFOLDS[key]["file"] for key in p.get("scaffold_ids") or SCAFFOLDS)
        elif workflow == "design.kejia_idr":
            if p.get("template_library", "upload") != "upload":
                needed_refs.add("kejia-idr/source/templates/" + p["template_library"])
        elif workflow in {"sequence.mpnn", "sequence.abmpnn"}:
            from mn_molecular_design_studio.mpnn_input import IMAGE, checkpoint

            model = "ab_mpnn" if workflow == "sequence.abmpnn" else p.get("model_type", "protein_mpnn")
            backend = p.get("backend", "auto")
            needed_images.add("mn-foundry:cu128" if backend == "foundry" else IMAGE)
            if backend == "auto" and model in {"protein_mpnn", "ligand_mpnn"} and not p.get("pack_side_chains"):
                needed_images.add("mn-foundry:cu128")
            level = p.get("noise_level")
            path = checkpoint(model, None if level in (None, "") else float(level))
            needed_refs.add(path.relative_to(reference_root()).as_posix())
            cpu_only = False
        elif workflow.startswith("analysis."):
            from mn_molecular_design_studio.engine.workflow_engine.workflows.analysis import IPSAE_IMAGE, PYROSETTA_IMAGE
            from mn_molecular_design_studio.quality_tools import WORKFLOWS as quality_workflows
            if "ipsae" in workflow:
                needed_images.add(IPSAE_IMAGE)
            elif "rosetta" in workflow:
                needed_images.add(PYROSETTA_IMAGE)
            elif workflow == "analysis.docked_pose_assess":
                from mn_molecular_design_studio.docked_pose_shortlist import assessment_tools
                from mn_molecular_design_studio.quality_tools import TOOLS as quality_tools

                needed_images.add(PYROSETTA_IMAGE)
                needed_images.update(quality_tools[name]["image"] for name in assessment_tools(p))
            elif workflow in quality_workflows:
                needed_images.add(quality_workflows[workflow]["image"])
                needed_refs.update(quality_workflows[workflow].get("references", []))
                cpu_only = cpu_only and not quality_workflows[workflow].get("gpu", False)
        elif workflow.startswith("design.bindcraft2"):
            from mn_molecular_design_studio.engine.workflow_engine.workflows.bindcraft2 import BINDCRAFT2_IMAGE
            needed_images.add(p.get("docker_image") or BINDCRAFT2_IMAGE)
            needed_refs.add("alphafold_models")
            cpu_only = False
        elif workflow == "design.freebindcraft":
            needed_refs.add("alphafold_models")
            cpu_only = False
        elif workflow == "design.turbocraft2":
            from mn_molecular_design_studio.engine.workflow_engine.workflows.bindcraft2 import TURBOCRAFT2_IMAGE
            needed_images.add(TURBOCRAFT2_IMAGE)
            needed_refs.add("alphafold_models")
            cpu_only = False
        elif workflow == "design.esmfold2_binder":
            from mn_molecular_design_studio.engine.workflow_engine.workflows.esm_binder import DEFAULT_BINDER_MODEL, ESMFOLD2_BINDER_IMAGE

            model_name = p.get("model_name", DEFAULT_BINDER_MODEL)
            needed_images.add(ESMFOLD2_BINDER_IMAGE)
            needed_refs.add(f"biohub-esm/binder-design/{model_name}")
            cpu_only = False
        elif workflow in {"sequence.esm_if1", "sequence.caliby", "sequence.boltzgen_inverse"}:
            from mn_molecular_design_studio.inverse_folding_input import ENGINES, weights
            engine = workflow.removeprefix("sequence.")
            needed_images.add(ENGINES[engine]["image"])
            needed_refs.update(path.relative_to(reference_root()).as_posix() for path in weights(engine, p))
            cpu_only = False
        elif workflow in {"design.rfantibody", "design.rfantibody_mimosa"}:
            from mn_molecular_design_studio.rfantibody_input import IMAGE, MIMOSA_IMAGE
            needed_images.add(MIMOSA_IMAGE if p.get("mimosa_enabled", False) else IMAGE)
            required_weights = ["RFdiffusion_Ab.pt"]
            if not p.get("generation_only", False):
                required_weights.append("RF2_ab.pt")
                if not p.get("use_abmpnn", False):
                    required_weights.append("ProteinMPNN_v48_noise_0.2.pt")
            needed_refs.update("rfantibody/" + name for name in required_weights)
            cpu_only = False
        elif workflow == "design.rfpeptides":
            from mn_molecular_design_studio.rfpeptides_input import WEIGHTS_RELATIVE_PATH
            needed_refs.add(WEIGHTS_RELATIVE_PATH.as_posix())
            cpu_only = False
        elif workflow == "design.rfdiffusion_beta_pairing":
            from mn_molecular_design_studio.engine.workflow_engine.workflows.rfdiffusion_beta_pairing import RF_IMAGE, TENSOR_IMAGE
            needed_images.update({RF_IMAGE, TENSOR_IMAGE})
            needed_refs.add("rfdiffusion_models/Complex_Fold_base_ckpt.pt")
            cpu_only = False
        else:
            if workflow.startswith(("design.", "refolding.", "sequence.")):
                cpu_only = False
            if "rfdiffusion3" in workflow:
                from mn_molecular_design_studio.rfdiffusion3_input import runtime_for

                needed_images.add(runtime_for(p)[0] if workflow == "design.rfdiffusion3" else "mn-foundry:cu128")
                needed_refs.add("foundry/rfd3_latest.ckpt")
            if workflow in {"design.rfd4_proteina","refolding.rfd4_proteina"}:
                from mn_molecular_design_studio.rfd4_proteina_input import CYCLIC_TASK, HF_REVISION, runtime_for
                needed_images.add(runtime_for(p.get("task", "protein_binder"))[0])
                bundle="rfd4-proteina/huggingface/hub/models--nvidia--RFD4-Proteina/snapshots/"+HF_REVISION
                needed_refs.update(bundle+"/"+name for name in ("config.json","model.safetensors"))
                o=p.get("options") or {}
                needs_oracle=(workflow=="design.rfd4_proteina" and p.get("task") != CYCLIC_TASK
                              and (o.get("refold",True) or o.get("apo") or o.get("reward_search")=="Best by refolding" or p.get("avoid_structures") or p.get("also_bind_structures")))
                if needs_oracle:
                    engine=o.get("folding_engine","openfold3_jax")
                    from mn_molecular_design_studio.engine.workflow_engine.workflows.rfd4_oracle import ORACLE_IMAGE
                    needed_images.add(ORACLE_IMAGE if engine=="openfold3_jax" else ENGINE_PROFILES[engine]["image"])
                    if engine=="openfold3_jax":
                        needed_refs.update(bundle+"/openfold3/weights/"+name for name in ("of3_ported_weights.bin.zst","of3_ported_weights.provenance.json"))
                    else:
                        other=requirements({"workflow":"refolding.optimized_prediction","parameters":{"engine":engine}},installed_images=installed_images)
                        needed_refs.update(other["references"])
                if o.get("cluster"): needed_images.add("mn-foldseek:10-941cd33-qc1")
            from mn_molecular_design_studio import generator_input
            if workflow in generator_input.WORKFLOWS.values():
                engine = next(k for k, v in generator_input.WORKFLOWS.items() if v == workflow)
                paths = generator_input.readiness(engine, p)["required"]
                needed_refs.update(Path(path).relative_to(reference_root()).as_posix() for path in paths)
            if "complexa" in workflow:
                from mn_molecular_design_studio.complexa_input import CHECKPOINTS
                needed_refs.update("proteina-complexa/ckpts/" + name for name in CHECKPOINTS[p.get("task", "protein_binder")])
            if workflow == "design.rfdiffusion_classic":
                needed_refs.add("rfdiffusion_models")
            for name, directory in (("genie3", "genie3"), ("pxdesign", "pxdesign"), ("protpardelle", "protpardelle-1c"), ("complexa", "proteina-complexa"), ("boltzgen", "boltzgen-cache")):
                if name in workflow:
                    needed_refs.add(directory)
    installed = installed_images if installed_images is not None else images()
    requested = payload.get("resources", {})
    selected = payload.get("parameters", {})
    p = selected[0] if isinstance(selected, list) else selected
    default_device = "auto"
    if not payload.get("graph") and workflows:
        from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import _get_function
        parameter = inspect.signature(_get_function(WORKFLOWS[workflows[0][0]])).parameters.get("gpu_device")
        if parameter is not None and parameter.default is not inspect.Parameter.empty:
            default_device = parameter.default
    devices = {str(item.get("gpu_device", default_device)) for _, item in workflows}
    if len(devices) > 1 and not requested.get("gpu_device") and not payload.get("graph"):
        raise ValueError("Selected inputs must share one GPU allocation; set resources.gpu_device for the batch.")
    device = str(requested.get("gpu_device", payload.get("gpu_device", p.get("gpu_device", default_device)))).removeprefix("device=")
    gpu_ids = [int(v) for v in device.split(",")] if device and all(v.isdigit() for v in device.split(",")) else []
    if gpu_ids and len(gpu_ids) < minimum_gpus:
        raise ValueError(f"This engine mode requires at least {minimum_gpus} GPU devices.")
    requested_count = requested.get("gpu_count", 1) if device in {"auto", "any"} else 1
    gpu_count = len(gpu_ids) or (0 if cpu_only or device in {"cpu", "none"} else max(requested_count, minimum_gpus))
    return {"images": {image: installed.get(image, "") for image in sorted(needed_images)},
            **({"images_by_workstation": images_by_workstation} if images_by_workstation else {}),
            "references": sorted(needed_refs),
            "code_revision": code_revision(), "reference_hashes": reference_fingerprints(needed_refs), "gpu_count": gpu_count, "gpu_ids": gpu_ids,
            "all_gpus": not cpu_only and device == "all",
            "min_vram_gb": max(8, float(requested.get("min_vram_gb", 0))) if gpu_count else 0, "cpu_threads": requested.get("cpu_cores") or max((item.get("cpu_cores") or item.get("cpu_threads") or 4 for _, item in workflows), default=4),
            "ram_gb": float(requested.get("ram_gb", 0)), "scratch_gb": float(requested.get("scratch_gb", 1))}


def gpu_details():
    """Device identity/telemetry; absence never invents a GPU architecture."""
    import csv
    import ctypes
    driver_api = None
    try:
        version = ctypes.c_int()
        if ctypes.CDLL('libcuda.so.1').cuDriverGetVersion(ctypes.byref(version)) == 0:
            driver_api = version.value
    except OSError:
        pass
    try:
        result = subprocess.run(['nvidia-smi', '--query-gpu=index,name,uuid,driver_version,compute_cap,memory.total,memory.free,utilization.gpu',
                                 '--format=csv,noheader,nounits'], capture_output=True, text=True, check=True, timeout=3)
        return {str(row[0]).strip(): dict(name=row[1].strip(), uuid=row[2].strip(), driver_version=row[3].strip(),
                    compute_capability=row[4].strip(), driver_cuda_api=driver_api, total_vram_gb=float(row[5])/1024,
                    free_vram_gb=float(row[6])/1024, utilization_percent=float(row[7]))
                for row in csv.reader(result.stdout.splitlines()) if len(row) == 8}
    except (OSError, subprocess.SubprocessError, ValueError):
        return {}


def reference_fingerprints(probes, cache=None, *, cached_only=False):
    """Hash required files, reusing fingerprints while the local file is unchanged."""
    from mn_molecular_design_studio.cache_provenance import file_digest
    from mn_molecular_design_studio.runtime import reference_root
    root = reference_root().resolve()
    cache = cache if isinstance(cache, dict) else None
    result = {}
    for relative in probes:
        key = str(relative)
        try:
            path = (root / key).resolve()
            if not path.is_relative_to(root) or not path.is_file():
                if cache is not None:
                    cache.pop(key, None)
                continue
            stat = path.stat()
        except OSError:
            if cache is not None:
                cache.pop(key, None)
            continue
        signature = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
        cached = cache.get(key) if cache is not None else None
        if cached and cached[0] == signature:
            digest = cached[1]
        elif cached_only:
            continue
        else:
            digest = file_digest(path)
            if cache is not None:
                cache[key] = (signature, digest)
        result[key] = digest
    return result
