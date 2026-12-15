"""Run OpenGBSA on an exact saved Studio MD segment."""
from __future__ import annotations

import logging
import math
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, Literal, get_args
from xml.etree import ElementTree

import yaml

from mn_molecular_design_studio.cache_provenance import file_digest
from mn_molecular_design_studio.engine.workflow_engine.core.docker_runner import run_docker_job
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import create_job, finish_job, read_json, write_json
from mn_molecular_design_studio.engine.workflow_engine.core.manifests import load_manifest
from mn_molecular_design_studio.engine.workflow_engine.tools import opengbsa as opengbsa_runtime
from mn_molecular_design_studio.engine.workflow_engine.workflows.md_analysis import _resolve_source_paths
from mn_molecular_design_studio.md_artifacts import OPENGBSA_SUMMARY_PATH, OPENGBSA_VIEW_PATH, safe_artifact_path
from mn_molecular_design_studio.pandamap_view import with_interaction_filters
from mn_molecular_design_studio.workspace import parallel_cpu_workers

WORKFLOW = "ligand.md.opengbsa"
TOOL = "opengbsa_analysis"
GBModel = Literal["OBC2", "OBC1", "HCT", "GBn", "GBn2"]
SurfaceModel = Literal["LCPO", "ACE"]
LCPOTyping = Literal["amber", "element"]
FrameSelection = Literal["sequential", "equidistant"]
GB_MODELS = get_args(GBModel)
SA_MODELS = get_args(SurfaceModel)
LCPO_TYPES = get_args(LCPOTyping)
_FRAME_ORDERS = get_args(FrameSelection)
DEFAULT_GB_MODEL = "OBC1"
DEFAULT_SA_MODEL = "LCPO"
DEFAULT_SALT_CONCENTRATION = 0.15
logger = logging.getLogger(__name__)


def solvation_options(parameters: dict[str, Any]) -> dict[str, Any]:
    """Resolve the default Amber preset and preserve explicit solvation choices."""
    gb_model = parameters.get("gb_model", DEFAULT_GB_MODEL)
    sa_model = parameters.get("sa_model", DEFAULT_SA_MODEL)
    typing = parameters.get("lcpo_typing")
    amber_compatible = parameters.get("amber_compatible")
    if amber_compatible is None:
        amber_compatible = (
            gb_model == DEFAULT_GB_MODEL and sa_model == DEFAULT_SA_MODEL and typing in (None, "amber")
        )
    if typing is None:
        typing = "amber" if amber_compatible else "element"
    return {
        "gb_model": gb_model, "sa_model": sa_model, "lcpo_typing": typing,
        "amber_compatible": amber_compatible,
        "salt_concentration": parameters.get("salt_concentration", DEFAULT_SALT_CONCENTRATION),
    }


def validate_options(parameters: dict[str, Any]) -> dict[str, Any]:
    solvation = solvation_options(parameters)
    if solvation["gb_model"] not in GB_MODELS:
        raise ValueError("Choose a supported OpenGBSA generalized Born model.")
    if solvation["sa_model"] not in SA_MODELS:
        raise ValueError("Choose LCPO or ACE for the OpenGBSA surface area model.")
    if solvation["lcpo_typing"] not in LCPO_TYPES:
        raise ValueError("Choose Amber or element-based LCPO atom typing.")
    if type(solvation["amber_compatible"]) is not bool:
        raise ValueError("OpenGBSA Amber compatibility must be enabled or disabled.")
    if parameters.get("frame_selection", "equidistant") not in _FRAME_ORDERS:
        raise ValueError("Choose sequential or evenly spaced OpenGBSA frames.")
    first = parameters.get("frame_start", 0)
    stop = parameters.get("frame_end")
    if type(first) is not int or first < 0 or (stop is not None and (type(stop) is not int or stop <= first)):
        raise ValueError("OpenGBSA needs a nonnegative start frame and an exclusive end frame greater than the start.")
    for name, default in (("max_frames", 50), ("frame_stride", 1)):
        value = parameters.get(name, default)
        if type(value) is not int or value < 1:
            raise ValueError(f"OpenGBSA {name.replace('_', ' ')} must be a positive integer.")
    cpu_cores = parameters.get("cpu_cores")
    if cpu_cores is not None and (type(cpu_cores) is not int or cpu_cores < 1):
        raise ValueError("OpenGBSA CPU cores must be a positive integer.")
    salt = solvation["salt_concentration"]
    if type(salt) not in (int, float) or not 0 <= salt <= 2:
        raise ValueError("Choose an OpenGBSA salt concentration between 0 and 2 M.")
    return solvation


def _saved_topologies(source: Path, topology: Path, trajectory: Path, *, explicit_selection: bool) -> dict[str, Path]:
    suffix = topology.suffix.lower()
    if suffix == ".xml":
        return {"complex_pdb": topology, "solvated_topology": topology.with_suffix(".pdb")}
    if suffix in {".prmtop", ".top", ".tpr"}:
        return {"complex_pdb": topology}
    production_tpr = trajectory.with_name(trajectory.stem.removesuffix("_whole") + ".tpr")
    if production_tpr.is_file():
        return {"complex_pdb": production_tpr}
    for root in (trajectory.parent / "ambertools_topology", source / "artifacts/md/ambertools_topology"):
        dry, solvated = root / "com.prmtop", root / "complex.prmtop"
        if dry.is_file() and solvated.is_file():
            files = {"complex_pdb": dry, "solvated_topology": solvated}
            receptor, ligand = root / "rec.prmtop", root / "lig.prmtop"
            if not explicit_selection and receptor.is_file() and ligand.is_file():
                files.update(receptor_topology=receptor, ligand_topology=ligand)
            return files
    system = trajectory.with_name(trajectory.stem.removesuffix("_production") + "_npt_system.xml")
    if system.is_file() and suffix == ".pdb":
        return {"complex_pdb": system, "solvated_topology": topology}
    raise ValueError("OpenGBSA needs a matching saved Amber topology, GROMACS TPR, or OpenMM System XML and PDB.")


def native_topology_digests(parameters: dict[str, Any]) -> dict[str, str]:
    source, topology, trajectory = _resolve_source_paths(
        parameters["source_run_dir"], parameters["topology_path"], parameters["trajectory_path"],
    )
    native = _saved_topologies(source, topology, trajectory,
                               explicit_selection=bool(parameters.get("ligand_selection") or parameters.get("receptor_selection")))
    digests = {}
    for label, path in native.items():
        path.resolve(strict=True).relative_to(source)
        digests[label] = file_digest(path)
    return digests


def _stage_system_xml(system: Path, coordinates: Path, input_root: Path) -> None:
    document = ElementTree.parse(system)
    # OMM serializes its force as a standard NonbondedForce plus plugin tuning options.
    # Restore the standard representation for OpenGBSA's ParmEd conversion.
    for force in document.findall("./Forces/Force[@type='OmmNonbondedForce']"):
        if force.find("Particles") is None or "ommFrom" in force.attrib:
            raise ValueError("The saved OMM CUDA system lacks the full nonbonded parameters.")
        force.set("type", "NonbondedForce")
        for key in tuple(force.attrib):
            if key.startswith("omm"):
                del force.attrib[key]
    document.write(input_root / "system.xml", encoding="utf-8", xml_declaration=True)
    shutil.copyfile(coordinates, input_root / "system.pdb")


def _opengbsa_interaction_artifact(run_dir: Path) -> str | None:
    try:
        path = safe_artifact_path(run_dir, OPENGBSA_VIEW_PATH)
        report = path.read_text(encoding="utf-8")
        if not report.strip():
            return None
        filtered = with_interaction_filters(report)
        if filtered != report:
            with TemporaryDirectory(prefix=".interaction-view-", dir=path.parent) as staging:
                updated = Path(staging) / path.name
                updated.write_text(filtered, encoding="utf-8")
                updated.replace(path)
        return OPENGBSA_VIEW_PATH
    except FileNotFoundError:
        return None
    except (OSError, ValueError) as exc:
        logger.warning("Could not register the OpenGBSA interaction report: %s", exc)
        return None


def run_opengbsa_analysis(
    *,
    source_run_dir: str | Path,
    topology_path: str | Path,
    trajectory_path: str | Path,
    ligand_selection: str = "",
    receptor_selection: str = "",
    gb_model: GBModel = DEFAULT_GB_MODEL,
    sa_model: SurfaceModel = DEFAULT_SA_MODEL,
    lcpo_typing: LCPOTyping | None = None,
    amber_compatible: bool | None = None,
    salt_concentration: float = DEFAULT_SALT_CONCENTRATION,
    frame_start: int = 0,
    frame_end: int | None = None,
    frame_stride: int = 1,
    max_frames: int = 50,
    frame_selection: FrameSelection = "equidistant",
    per_residue_decomposition: bool = False,
    use_gpu: bool = True,
    gpu_device: str = "auto",
    cpu_cores: int | None = None,
    source_segments: list[dict[str, Any]] | None = None,
    expected_source_sha256: dict[str, str] | None = None,
) -> Path:
    """Score binding enthalpy and optional residue contributions with OpenGBSA."""
    solvation = validate_options(locals())
    source, topology, trajectory = _resolve_source_paths(source_run_dir, topology_path, trajectory_path)
    ligand_selection = ligand_selection.strip()
    receptor_selection = receptor_selection.strip()
    native = _saved_topologies(source, topology, trajectory,
                               explicit_selection=bool(ligand_selection or receptor_selection))
    system = native["complex_pdb"]
    source_files = {"topology": topology, "trajectory": trajectory, **native}
    relative_paths = {label: path.resolve(strict=True).relative_to(source).as_posix()
                      for label, path in source_files.items()}
    digests = {label: file_digest(path) for label, path in source_files.items()}
    if any(digests.get(label) != digest for label, digest in (expected_source_sha256 or {}).items()):
        raise ValueError("The saved MD topology or trajectory changed after it was selected.")
    if not use_gpu or str(gpu_device).lower() in {"none", "cpu"}:
        gpu_device = "none"
    platform = "CPU" if gpu_device == "none" else "CUDA"
    cpu_limit = parallel_cpu_workers()
    cpu_cores = min(cpu_cores or cpu_limit, cpu_limit)
    threads_per_worker = cpu_cores
    analysis = {
        **solvation,
        "frame_start": frame_start, "frame_end": frame_end, "frame_stride": frame_stride,
        "max_frames": max_frames, "frame_selection": frame_selection,
        "run_per_residue_decomposition": per_residue_decomposition, "decomp_frames": min(10, max_frames),
    }
    if platform == "CPU":
        candidate_frames = max_frames if frame_end is None else min(max_frames, len(range(frame_start, frame_end, frame_stride)))
        analysis["max_workers"] = min(cpu_cores, candidate_frames)
        threads_per_worker = cpu_cores // analysis["max_workers"]
    if ligand_selection:
        analysis["ligand_selection"] = ligand_selection
    if receptor_selection:
        analysis["receptor_selection"] = receptor_selection
    inputs = {"source_run_dir": str(source), "topology_path": str(topology), "trajectory_path": str(trajectory)}
    parameters = {**analysis, "platform": platform, "gpu_device": gpu_device, "cpu_cores": cpu_cores,
                  "source_segments": source_segments or []}
    job = create_job("md-analysis", "opengbsa_analysis", TOOL, inputs, parameters)
    input_root = job.artifacts_dir / "input"
    input_root.mkdir(parents=True, exist_ok=True)
    result_root = job.artifacts_dir / "opengbsa"
    result_root.mkdir(parents=True, exist_ok=True)
    summary_path = OPENGBSA_SUMMARY_PATH
    try:
        input_config = {label: f"/source/{relative_paths[label]}" for label in (*native, "trajectory")}
        if system.suffix.lower() == ".xml":
            _stage_system_xml(system, native["solvated_topology"], input_root)
            input_config.update(complex_pdb="/work/artifacts/input/system.xml",
                                solvated_topology="/work/artifacts/input/system.pdb")
        config = {"input_files": input_config, "analysis_settings": analysis,
                  "platform_settings": {"preferred_platform": platform, "strict_platform": True},
                  "advanced_settings": {"n_jobs": cpu_cores}}
        (input_root / "opengbsa.yaml").write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
        shutil.copyfile(opengbsa_runtime.__file__, input_root / "run_opengbsa.py")
        metadata_path = job.run_dir / "metadata.json"
        metadata = read_json(metadata_path)
        write_json(metadata_path, {**metadata, "workflow": WORKFLOW, "engine": "OpenGBSA 0.0.26"})
        return_code = run_docker_job(
            job.run_dir, load_manifest(TOOL), ["python", "/work/artifacts/input/run_opengbsa.py"], gpu_device=gpu_device,
            extra_mounts=[(source, "/source", True)], use_host_user=True, working_dir="/work",
            environment={"OPENMM_CPU_THREADS": str(threads_per_worker), "MPLCONFIGDIR": "/tmp"},
        )
        if return_code:
            stderr = (job.run_dir / "stderr.log").read_text(encoding="utf-8", errors="replace")
            if "No LCPO parameters found" in stderr:
                raise ValueError("LCPO has no parameters for an atom in this complex. Select ACE and rerun OpenGBSA.")
            raise RuntimeError(f"OpenGBSA exited with code {return_code}. See the job logs.")
        native_summary = yaml.safe_load((result_root / "results_summary.yaml").read_text(encoding="utf-8"))["mmgbsa"]
        mean = float(native_summary["mean_binding_energy"])
        if not math.isfinite(mean) or int(native_summary["n_frames"]) < 1:
            raise ValueError("OpenGBSA returned no finite binding enthalpy estimate.")
        frame_csv, = result_root.glob("fixed_enhanced_mmgbsa_results_*.csv")
        metrics = {"binding_enthalpy_kcal_mol": mean, "frames": int(native_summary["n_frames"]),
                   "platform": native_summary.get("platform_used") or platform,
                   **solvation}
        deviation = native_summary.get("std_dev")
        if deviation is not None and math.isfinite(float(deviation)):
            metrics["frame_std_dev_kcal_mol"] = float(deviation)
        artifacts = {"md_analysis_summary": summary_path,
                     "frame_energies": frame_csv.relative_to(job.run_dir).as_posix(),
                     "native_summary": "artifacts/opengbsa/results_summary.yaml"}
        if interaction_view := _opengbsa_interaction_artifact(job.run_dir):
            artifacts["interaction_view"] = interaction_view
        if (result_root / "per_residue_detailed.csv").is_file():
            artifacts["per_residue_energies"] = "artifacts/opengbsa/per_residue_detailed.csv"
        write_json(job.run_dir / summary_path, {"success": True, "source_run_dir": str(source),
                   "source_files": relative_paths, "source_sha256": digests, "parameters": parameters,
                   "metrics": metrics, "artifacts": artifacts})
        finish_job(job.run_dir, True, {"outputs": artifacts, "metrics": metrics,
                                     "downstream_artifacts": {"md_analysis_summary": summary_path}})
    except Exception as exc:
        finish_job(job.run_dir, False, {"error": str(exc)})
    return job.run_dir
