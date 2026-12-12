"""Model profiles and batch adapter for the pinned native CUDA predictor."""

from __future__ import annotations

import math
import shlex
from pathlib import Path


SOURCE_COMMIT = "1063c96361a3f01bae8139e7cb04099545cca011"
IMAGE = f"mn-localfold-cuda:af3-{SOURCE_COMMIT[:7]}-cu128"
REFERENCE_SUBDIR = Path("localfold-cuda") / SOURCE_COMMIT[:7] / "af3"
CCD_PATH = Path("ccd/components.cif")

MODELS = {
    "af3_cuda": ("af3", "AlphaFold 3"),
    "boltz2_cuda": ("boltz2", "Boltz-2"),
    "chai1_cuda": ("chai1", "Chai-1"),
    "protenix2_cuda": ("protenix2", "Protenix V2"),
    "intellifold2_cuda": ("intellifold2", "IntelliFold-2"),
    "rosettafold3_cuda": ("rosettafold3", "RoseTTAFold3"),
    "openbind0_cuda": ("openbind0", "OpenBind-0"),
    "opendde_cuda": ("opendde", "OpenDDE"),
    "opendde_v2_cuda": ("opendde_v2", "OpenDDE-v2"),
    "mol1_cuda": ("mol1", "Mol-1"),
    "helico_cuda": ("helico", "Helico"),
}
MSA_CAP = {"boltz2": 16384, "opendde": 1280, "opendde_v2": 1280}


def engine_profiles() -> dict:
    profiles = {}
    for engine, (model, label) in MODELS.items():
        has_msa = model != "helico"
        settings = [
            {"key": "sampling_steps", "label": "Diffusion steps", "default": 200,
             "min": 1, "max": 1000, "step": 10},
        ]
        if has_msa:
            settings.append({
                "key": "max_msa_seqs", "label": "Maximum MSA sequences", "default": 1024,
                "min": 1, "max": MSA_CAP.get(model, 1024), "step": 128,
                "help": "Limit the rows staged for this job. The full alignment stays in the reference cache.",
            })
        else:
            settings.append({
                "key": "contacts", "label": "Residue contact map", "type": "text", "multiline": True, "default": "",
                "help": "Optional contact pairs for one input. Enter one pair per line using A:1 A:20 or 1 20.",
            })
        profiles[engine] = {
            "label": f"{label} (CUDA)", "code_version": f"colabfold-cuda {SOURCE_COMMIT[:7]}",
            "optimized": False, "image": IMAGE, "api_engine": "localfold_cuda", "native_cuda_model": model,
            "input_kind": "af3_json", "modes": ("off",), "gpu_count": {},
            "molecule_inputs": ("dna_sequences", "rna_sequences", "ligand_ccd_codes", "ligand_smiles"),
            "default_samples": 1, "max_samples": 100, "default_recycles": 4 if model == "chai1" else 3,
            "supports_msa": has_msa, "supports_msa_upload": has_msa, "supports_templates": has_msa,
            "terms": model == "af3", "settings": tuple(settings),
            "input_summary": (
                "Predict molecular structures on the native CUDA runner with full PAE output."
                if has_msa else "Predict structures from sequences and optional residue contacts with full PAE output."
            ),
        }
    return profiles


def required_references(model: str) -> tuple[str, ...]:
    files = [CCD_PATH, Path(f"af3am-{model}/{model}.int8.bin.zst")]
    if model == "chai1":
        files.append(Path("af3am-esm2/esm2.bin.zst"))
    return tuple((REFERENCE_SUBDIR / file).as_posix() for file in files)


def stage_batch(run_dir: Path, raw_root: Path, output_dir: Path, items: list[dict],
                model: str, reference: Path, options: dict, *, recycles: int, samples: int) -> list[str]:
    missing = [file for file in required_references(model) if not (reference / file).is_file()]
    if missing:
        raise FileNotFoundError("Install the CUDA prediction references for this model: " + ", ".join(missing))

    def mounted(path: Path) -> str:
        return f"/work/{path.relative_to(run_dir).as_posix()}"

    lines = []
    for item in items:
        item_dir = output_dir / item["id"]
        item_dir.mkdir(parents=True, exist_ok=True)
        lines.append(shlex.join([mounted(item_dir / "fold.cif"), f"--job={item['input']}"]))
    batch = raw_root / "cuda-batch.txt"
    batch.write_text("\n".join(lines) + "\n", encoding="utf-8")
    arguments = [
        "--network", "none", "--mount", f"type=bind,src={reference / REFERENCE_SUBDIR},dst=/weights",
        IMAGE, f"--model={model}", "--weights-dir=/weights", f"--ccd=/weights/{CCD_PATH.as_posix()}",
        f"--batch={mounted(batch)}", f"--samples={samples}", f"--recycles={recycles}",
        f"--steps={options['sampling_steps']}",
    ]
    if model != "helico":
        arguments.append(f"--max-msa={options['max_msa_seqs'] if options.get('use_msa', True) else 1}")
    if model == "af3":
        arguments.extend(("--update=euler", "--schedule=karras"))
    if model == "chai1":
        arguments.append("--chai-second-order")
    if options.get("contacts", "").strip():
        contacts = raw_root / "contacts.txt"
        contacts.write_text(options["contacts"].rstrip() + "\n", encoding="utf-8")
        arguments.append(f"--contacts={mounted(contacts)}")
    return arguments


def batch_results(run_dir: Path, output_dir: Path, items: list[dict], samples: int) -> dict:
    """Translate the native batch files into the shared Studio result contract."""
    from mn_molecular_design_studio.cofolding_results import af3_pae_sidecar, read_payload

    rows = []
    for item in items:
        folder = output_dir / item["id"]
        stems = ["fold"] if samples == 1 else [f"fold_sample{index}" for index in range(samples)]
        outputs = []
        for stem in stems:
            structure = folder / f"{stem}.cif"
            summary_path = folder / f"{stem}_summary_confidences.json"
            if not (structure.is_file() and summary_path.is_file() and af3_pae_sidecar(structure)):
                continue
            summary = read_payload(summary_path)
            if not summary:
                continue
            score = summary.get("ranking_score")
            rank = float(score) if isinstance(score, (float, int)) and math.isfinite(score) else -math.inf
            outputs.append((rank, structure.relative_to(run_dir).as_posix()))
        outputs.sort(key=lambda result: result[0], reverse=True)
        completed = len(outputs) == samples
        rows.append({
            "id": item["id"], "status": "completed" if completed else "failed",
            "outputs": [path for _, path in outputs],
            **({} if completed else {
                "error": f"CUDA runner produced {len(outputs)} of {samples} predictions with full confidence data. See the run logs.",
            }),
        })
    return {"api_version": "cf-af3-batch/v1", "items": rows,
            "execution": {"batch_execution": "single_container_persistent_model"}}
