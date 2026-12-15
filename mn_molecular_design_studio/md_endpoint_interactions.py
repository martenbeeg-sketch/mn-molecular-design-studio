"""Generate the PandaMap view for a saved MM/GBSA scoring frame."""
from __future__ import annotations

import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from mn_molecular_design_studio.engine.workflow_engine.core.docker_runner import build_docker_command
from mn_molecular_design_studio.md_artifacts import safe_artifact_path
from mn_molecular_design_studio.native_execution import record_process
from mn_molecular_design_studio.pandamap_view import with_interaction_filters
from mn_molecular_design_studio.quality_tools import TOOLS


def _pandamap_pose(text: str, ligand_resname: str) -> str:
    """Mark the selected ligand as HETATM for PandaMap's PDB reader."""
    lines = []
    selected_residues = set()
    for line in text.splitlines(keepends=True):
        if line.startswith(("ATOM  ", "HETATM")) and line[17:20].strip() == ligand_resname:
            selected_residues.add(line[21:27])
            line = "HETATM" + line[6:]
        lines.append(line)
    if len(selected_residues) != 1:
        raise ValueError(f"Expected one {ligand_resname} residue in the MM/GBSA interaction pose.")
    return "".join(lines)


def add_mmgbsa_interaction_view(run_dir: Path, endpoint: dict) -> None:
    """Attach the viewer artifact when the scoring run saved a pose."""
    pose = endpoint.get("interaction_pose")
    if endpoint.get("status") != "success" or not isinstance(pose, dict):
        return
    view = {"tool": "PandaMap", "source_frame": pose.get("source_frame")}
    endpoint["interaction_view"] = view
    if pose.get("error"):
        view["error"] = "Could not extract the first scored pose."
        return

    try:
        run_dir = run_dir.resolve(strict=True)
        path = Path(pose["path"])
        if path.is_absolute():
            path = path.relative_to("/work") if path.is_relative_to("/work") else path.resolve().relative_to(run_dir)
        input_path = safe_artifact_path(run_dir, path.as_posix())
        name = str(pose["ligand_resname"]).strip()
        pdb = _pandamap_pose(input_path.read_text(encoding="utf-8"), name)
        output_dir = run_dir / "artifacts" / "md" / "mmgbsa_interactions"
        output_dir.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=".pandamap-", dir=output_dir) as staging:
            staging = Path(staging)
            (staging / "pose.pdb").write_text(pdb, encoding="utf-8")
            workdir = "/work/" + staging.relative_to(run_dir).as_posix()
            command = build_docker_command(
                {"image": TOOLS["pandamap"]["image"], "entrypoint": "python"},
                run_dir,
                ["-m", "pandamap.cli", "pose.pdb", "--ligand", name,
                 "--3d", "--3d-output", "structure_3d.html", "--output", "/tmp/mmgbsa_interactions.png"],
                gpu_device="none",
                environment={"HOME": "/tmp", "MPLBACKEND": "Agg", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"},
                use_host_user=True,
                working_dir=workdir,
            )
            command[3:3] = ["--network", "none", "--pull", "never"]
            with (output_dir / "pandamap.log").open("w", encoding="utf-8") as log:
                result = record_process(
                    run_dir, command, native_invocations=1, gpu_slots=0, runner=subprocess.run,
                    stdout=log, stderr=subprocess.STDOUT, check=False,
                )
            generated = staging / "structure_3d.html"
            if result.returncode or not generated.is_file() or not generated.stat().st_size:
                raise ValueError("PandaMap could not render the first scored pose. See pandamap.log.")
            report = generated.read_text(encoding="utf-8")
            generated.write_text(with_interaction_filters(report), encoding="utf-8")
            output_path = output_dir / generated.name
            generated.replace(output_path)
        view["path"] = output_path.relative_to(run_dir).as_posix()
    except (OSError, KeyError, ValueError, subprocess.SubprocessError) as exc:
        view["error"] = str(exc)
