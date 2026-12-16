"""Discover and authorize saved MD trajectory inputs for Studio clients and workers."""
from __future__ import annotations

from copy import deepcopy
from functools import lru_cache
import json
import os
from pathlib import Path, PurePosixPath
from time import monotonic
from typing import Any

from mn_molecular_design_studio.md_artifacts import safe_artifact_path


_TRAJECTORY_SUFFIXES = {".dcd", ".xtc", ".trr", ".nc", ".netcdf", ".h5", ".hdf5"}
_TOPOLOGY_SUFFIXES = {".pdb", ".ent", ".gro", ".cif", ".mmcif", ".prmtop", ".parm7", ".psf", ".top"}
_TRAJECTORY_KEYS = ("production_trajectory", "native_production_trajectory", "trajectory", "trajectory_path")
_TOPOLOGY_KEYS = (
    "production_pdb", "production_topology", "production_gro", "system_pdb", "npt_pdb",
    "protein_prepared", "prepared_complex", "topology", "topology_path", "system_topology",
)


def indexed_production_segments(database, user, project_id):
    """List completed production records without loading reports or coordinates."""
    groups = {row["id"]: row for row in database.groups(
        user, project_id=project_id, scope="all", collection="all"
    ) if row["project_id"] == project_id}
    if not groups:
        return []
    with database.connection() as connection:
        rows = connection.execute(
            """SELECT o.id, o.group_id, o.context, o.run_id, m.name AS molecule_name
               FROM molecule_observations o
               LEFT JOIN molecule_members m ON m.molecule_id=o.molecule_id AND m.group_id=o.group_id
               WHERE o.namespace='md.production'
                 AND o.group_id IN (SELECT value FROM json_each(?))
               ORDER BY o.created_at DESC, o.id""", (json.dumps(list(groups)),)
        ).fetchall()
    segments = {}
    for row in rows:
        context = json.loads(row["context"])
        if str(context.get("production_status") or "").lower() not in {"completed", "success", "succeeded"}:
            continue
        group = groups[row["group_id"]]
        origin = group["origin"]
        node = (context.get("_replica_node") or context.get("source_node") or context.get("source_node_id")
                or origin.get("_replica_node") or origin.get("source_node"))
        group_name = context.get("source_task_group") or context.get("task_group") or origin.get("task_group")
        run = context.get("source_run_id") or row["run_id"]
        study = context.get("study_id")
        segment = context.get("source_production_run_id")
        if group_name != "ligand-md" or not all((run, study, segment)):
            continue
        key = (node or "", run, study, segment)
        if key in segments:
            continue
        replica = context.get("replica_index")
        label = " · ".join(str(value) for value in (
            context.get("dataset_name") or group["name"],
            context.get("compound_id") or row["molecule_name"], context.get("target_receptor"),
            context.get("target_pdb_id") or context.get("pdb_id"), context.get("md_engine"),
            f"replica {replica}" if replica is not None else "", segment,
        ) if value)
        segments[key] = {"id": row["id"], "node_id": node, "run_id": run, "study_id": study,
                         "segment_id": segment, "label": label}
    return list(segments.values())


def _read_json(path: Path) -> dict[str, Any]:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError):
        return {}
    return payload if isinstance(payload, dict) else {}


def _finite_number(value: Any) -> float | None:
    if isinstance(value, bool):
        return None
    try:
        import math
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return number if math.isfinite(number) else None


def _safe_run_file(root: Path, relative: str) -> Path | None:
    """Resolve a relative artifact path without following it outside the job."""
    try:
        return safe_artifact_path(root.resolve(strict=True), relative)
    except (OSError, RuntimeError, ValueError):
        return None


def _path_candidates_from_output(
    source_root: Path,
    value: Any,
    *,
    segment_run_id: str,
    known_legacy_run_ids: set[str],
) -> list[Path]:
    """Map an old container output path to an exact in-run artifact path.

    Legacy output references include paths such as ``/output/<run-id>/x.dcd``
    and ``/prepared-system/<prep-run-id>/system.pdb``. The ID and full suffix
    are honored; a same-named file elsewhere is never substituted.
    """
    raw = str(value or "").strip()
    if not raw or "\\" in raw or "\x00" in raw:
        return []
    path = PurePosixPath(raw)
    choices: list[str] = []
    if not path.is_absolute():
        relative = path.as_posix()
        if relative.startswith("artifacts/"):
            choices.append(relative)
        if segment_run_id:
            choices.append(f"artifacts/legacy/{segment_run_id}/{relative}")
            choices.append(f"artifacts/md/{relative}")
            choices.append(f"artifacts/{relative}")
    else:
        parts = path.parts[1:]
        if parts[:1] == ("work",):
            choices.append(PurePosixPath(*parts[1:]).as_posix())
        if len(parts) >= 3 and parts[0] in {"output", "prepared-system", "source", "prepared-system-output"}:
            run_id = parts[1]
            if run_id in known_legacy_run_ids and parts[2:]:
                choices.append(f"artifacts/legacy/{run_id}/" + PurePosixPath(*parts[2:]).as_posix())
            # Native output directories can live at the job's artifact root.
            if run_id == segment_run_id and parts[2:]:
                choices.append("artifacts/" + PurePosixPath(*parts[2:]).as_posix())
        # Accept an original host path only if it points inside this owner job.
        try:
            resolved = Path(raw).expanduser().resolve(strict=True)
            resolved.relative_to(source_root.resolve(strict=True))
            if resolved.is_file():
                return [resolved]
        except (OSError, RuntimeError, ValueError):
            pass
    found: list[Path] = []
    seen: set[Path] = set()
    for relative in choices:
        candidate = _safe_run_file(source_root, relative)
        if candidate is not None and candidate not in seen:
            found.append(candidate)
            seen.add(candidate)
    return found


def _walk_files(root: Path, suffixes: set[str], *, limit: int = 20_000) -> list[Path]:
    """Enumerate candidate paths only; never open coordinate files in the UI."""
    try:
        safe_root = root.resolve(strict=True)
        if not safe_root.is_dir():
            return []
    except (OSError, RuntimeError):
        return []
    found: list[Path] = []
    for current, dirnames, filenames in os.walk(safe_root, followlinks=False):
        current_path = Path(current)
        dirnames[:] = [name for name in dirnames if not (current_path / name).is_symlink()]
        for filename in filenames:
            path = current_path / filename
            if path.is_symlink() or path.suffix.lower() not in suffixes:
                continue
            try:
                resolved = path.resolve(strict=True)
                resolved.relative_to(safe_root)
            except (OSError, RuntimeError, ValueError):
                continue
            if resolved.is_file():
                found.append(resolved)
                if len(found) >= limit:
                    return sorted(set(found))
    return sorted(set(found))


def _result_outputs(result: dict[str, Any]) -> dict[str, Any]:
    md_result = result.get("md_result") if isinstance(result.get("md_result"), dict) else {}
    outputs = md_result.get("output_files") if isinstance(md_result.get("output_files"), dict) else {}
    if not outputs and isinstance(result.get("output_files"), dict):
        outputs = result["output_files"]
    return outputs


def _unique_paths(paths: list[Path]) -> list[Path]:
    result: list[Path] = []
    seen: set[Path] = set()
    for path in paths:
        resolved = path.resolve()
        if resolved not in seen:
            result.append(resolved)
            seen.add(resolved)
    return result


def _artifact_choices(
    source_root: Path,
    *,
    result: dict[str, Any],
    segment_run_id: str,
    legacy_run_ids: set[str],
    native: bool,
) -> tuple[list[Path], list[Path]]:
    outputs = _result_outputs(result)
    trajectories: list[Path] = []
    topologies: list[Path] = []
    trajectory_keys = _TRAJECTORY_KEYS if native else ("production_trajectory",)
    topology_keys = _TOPOLOGY_KEYS if native else (
        "production_pdb", "production_topology", "production_gro", "system_pdb",
        "npt_pdb", "protein_prepared", "prepared_complex",
    )
    for key in trajectory_keys:
        raw = outputs.get(key)
        if raw:
            trajectories.extend(_path_candidates_from_output(
                source_root, raw, segment_run_id=segment_run_id,
                known_legacy_run_ids=legacy_run_ids,
            ))
    for key in topology_keys:
        raw = outputs.get(key)
        if raw:
            topologies.extend(_path_candidates_from_output(
                source_root, raw, segment_run_id=segment_run_id,
                known_legacy_run_ids=legacy_run_ids,
            ))
    if native:
        search_roots = [source_root / "artifacts" / "md", source_root / "artifacts" / "input"]
    else:
        # Imported segments must be resolved only through the exact paths in
        # this production result. Never substitute a file found in this or
        # another segment directory, even when its basename happens to match.
        search_roots = []
    # Native jobs may lack a normalized output path, so a scan within their
    # own artifacts remains a bounded fallback. Imported jobs may not.
    if native and not trajectories:
        for root in search_roots:
            trajectories.extend(_walk_files(root, _TRAJECTORY_SUFFIXES))
    if native and not topologies:
        for root in search_roots:
            topologies.extend(_walk_files(root, _TOPOLOGY_SUFFIXES))
    trajectories = _unique_paths(trajectories)
    topologies = _unique_paths(topologies)
    return trajectories, topologies


def _output_duration(result: dict[str, Any]) -> float | None:
    md_result = result.get("md_result") if isinstance(result.get("md_result"), dict) else {}
    production = ((md_result.get("equilibration_stats") or {}).get("production")
                  if isinstance(md_result.get("equilibration_stats"), dict) else None)
    production = production if isinstance(production, dict) else {}
    for value in (production.get("duration_ns"), md_result.get("production_duration_ns"), result.get("production_ns")):
        number = _finite_number(value)
        if number is not None and number > 0:
            return number
    return None


def _segment_record(run_id: str, production: dict[str, Any], result: dict[str, Any]) -> dict[str, Any]:
    duration = _finite_number(production.get("segment_duration_ns"))
    if duration is None:
        duration = _output_duration(result)
    if duration is not None and duration <= 0:
        duration = None
    return {
        "run_id": str(run_id),
        "continuation_of_run_id": str(production.get("continuation_of_run_id") or "") or None,
        "previous_duration_ns": _finite_number(production.get("previous_duration_ns")),
        "target_duration_ns": _finite_number(production.get("target_duration_ns")),
        "segment_duration_ns": duration,
        "trajectory_appended": production.get("trajectory_appended"),
        "duration_status": "recorded" if duration is not None else "unknown",
    }


def _identity_label(study: dict[str, Any], job: dict[str, Any]) -> str:
    compound = str(study.get("compound_name") or study.get("compound_id") or job.get("campaign_name") or "compound unknown")
    target = str(study.get("target_pdb_id") or job.get("pdb_id") or "target unknown")
    pose = str(study.get("source_pose_id") or "pose unknown")
    tool = str(study.get("source_tool") or job.get("tool") or "source tool unknown")
    rank = study.get("source_pose_rank")
    rank_label = f" · rank {rank}" if rank is not None else ""
    return f"{compound} · {target} · {pose}{rank_label} · {tool}"


def _study_source_options(source_root: Path, job: dict[str, Any]) -> list[dict[str, Any]]:
    """Build one independently selectable option per recorded production segment."""
    try:
        source_root = source_root.resolve(strict=True)
        manifest_path = _safe_run_file(source_root, "artifacts/md/study.json")
    except (OSError, RuntimeError):
        return []
    if manifest_path is None:
        return []
    manifest = _read_json(manifest_path)
    if manifest.get("schema_version") != 1 or not isinstance(manifest.get("studies"), list):
        return []
    output: list[dict[str, Any]] = []
    for study_index, study in enumerate(manifest["studies"]):
        if not isinstance(study, dict):
            continue
        production_runs = study.get("production_runs")
        if not isinstance(production_runs, list):
            continue
        known_ids = {
            str(item.get("run_id")) for item in production_runs if isinstance(item, dict) and item.get("run_id")
        }
        preparations = study.get("preparation_runs") if isinstance(study.get("preparation_runs"), list) else []
        known_ids.update(str(item.get("run_id")) for item in preparations if isinstance(item, dict) and item.get("run_id"))
        for production in production_runs:
            if not isinstance(production, dict) or str(production.get("status") or "").lower() not in {"completed", "success", "succeeded"}:
                continue
            segment_id = str(production.get("run_id") or "")
            result_path = _safe_run_file(source_root, str(production.get("result_path") or ""))
            # New normalized manifests store exact run-relative trajectory and
            # topology paths. Use them directly and avoid opening potentially
            # large legacy result files on every UI rerun.
            normalized_trajectory = production.get("trajectory_path")
            normalized_topology = production.get("topology_path")
            production_result = {}
            if normalized_trajectory:
                trajectory = _safe_run_file(source_root, str(normalized_trajectory))
                trajectories = [trajectory] if trajectory else []
            else:
                production_result = _read_json(result_path) if result_path else {}
                trajectories, _unused = _artifact_choices(
                    source_root, result=production_result, segment_run_id=segment_id,
                    legacy_run_ids=known_ids, native=False,
                )
            if normalized_topology:
                topology = _safe_run_file(source_root, str(normalized_topology))
                topologies = [topology] if topology else []
            else:
                if not production_result:
                    production_result = _read_json(result_path) if result_path else {}
                _unused, topologies = _artifact_choices(
                    source_root, result=production_result, segment_run_id=segment_id,
                    legacy_run_ids=known_ids, native=False,
                )
            if not segment_id or not trajectories or not topologies:
                continue
            segment = _segment_record(segment_id, production, production_result)
            for trajectory in trajectories:
                output.append({
                    "option_id": f"study:{study_index}:{segment_id}:{trajectory.relative_to(source_root).as_posix()}",
                    "label": f"{_identity_label(study, job)} · segment {segment_id} · {trajectory.name}",
                    "study": study,
                    "segment": segment,
                    "trajectory_path": trajectory,
                    "topology_paths": topologies,
                    "source_result_path": result_path.relative_to(source_root).as_posix() if result_path else "",
                    "lineage_known": True,
                })
    return output


def _native_source_options(source_root: Path, job: dict[str, Any]) -> list[dict[str, Any]]:
    engine_result_path = "artifacts/md/result.json"
    has_engine_result = (source_root / engine_result_path).exists()
    result_path = engine_result_path if has_engine_result else "result.json"
    report = _safe_run_file(source_root, result_path)
    result = _read_json(report) if report else {}
    if has_engine_result and result.get("success") is not True:
        return []
    metadata = _read_json(source_root / "metadata.json")
    md_result = result.get("md_result") if isinstance(result.get("md_result"), dict) else {}
    production_stats = ((md_result.get("equilibration_stats") or {}).get("production")
                        if isinstance(md_result.get("equilibration_stats"), dict) else None)
    production_stats = production_stats if isinstance(production_stats, dict) else {}
    production = {
        "run_id": str(metadata.get("run_id") or job.get("run_id") or source_root.name),
        "continuation_of_run_id": metadata.get("continuation_of_run_id"),
        "previous_duration_ns": metadata.get("previous_duration_ns"),
        "target_duration_ns": metadata.get("target_duration_ns"),
        "segment_duration_ns": production_stats.get("duration_ns"),
        "trajectory_appended": production_stats.get("trajectory_appended"),
    }
    segment_id = production["run_id"]
    if has_engine_result:
        outputs = _result_outputs(result)
        exact_keys = ("production_trajectory", "production_pdb", "production_topology", "production_gro", "system_pdb")
        artifacts = {"output_files": {key: outputs[key] for key in exact_keys if key in outputs}}
        if str(result.get("engine") or "").casefold() == "gromacs":
            preparation = result.get("preparation") or {}
            amber = (preparation.get("output_files") or {}).get("amber_complex_prmtop")
            if amber:
                # GROMACS exports the solvated system in this atom order. Its PDB
                # lacks ligand bonds required for MDTraj's periodic imaging.
                artifacts = {"output_files": {"production_trajectory": outputs.get("production_trajectory"),
                                              "production_topology": amber}}
    else:
        artifacts = result
    trajectories, topologies = _artifact_choices(
        source_root, result=artifacts, segment_run_id=segment_id,
        legacy_run_ids=set(), native=not has_engine_result,
    )
    if has_engine_result and not topologies:
        return []
    segment = _segment_record(segment_id, production, result)
    if not segment.get("segment_duration_ns") and not segment.get("target_duration_ns"):
        segment["duration_status"] = "unknown"
    identity = {
        "compound_name": metadata.get("campaign_name") or job.get("campaign_name"),
        "target_pdb_id": metadata.get("pdb_id") or result.get("pdb_id"),
        "source_pose_id": metadata.get("source_pose_id") or metadata.get("selected_ligand_key"),
        "source_tool": metadata.get("tool") or job.get("tool"),
        "ligand_resname": (metadata.get("ligand_resname") or metadata.get("selected_ligand_resname")
                           or result.get("ligand_resname") or result.get("selected_ligand_resname")),
    }
    output = []
    for trajectory in trajectories:
        output.append({
            "option_id": f"native:{trajectory.relative_to(source_root).as_posix()}",
            "label": f"{_identity_label(identity, job)} · segment {segment_id} · {trajectory.name}",
            "study": identity,
            "segment": segment,
            "trajectory_path": trajectory,
            "topology_paths": topologies,
            "source_result_path": result_path,
            "lineage_known": False,
        })
    return output


def discover_source_options(job: dict[str, Any]) -> list[dict[str, Any]]:
    source_root = Path(str(job.get("run_dir") or "")).expanduser()
    try:
        source_root = source_root.resolve(strict=True)
    except (OSError, RuntimeError):
        return []
    study_manifest = source_root / "artifacts" / "md" / "study.json"
    options = _study_source_options(source_root, job)
    if options or study_manifest.exists():
        # A present aggregate manifest is authoritative. Do not reinterpret a
        # broken or incomplete aggregate as one untracked native trajectory.
        return options
    # Native Studio MD jobs have no cross-run study manifest. Their one
    # trajectory is handled as one segment; an unrecorded duration stays unknown.
    return _native_source_options(source_root, job)


@lru_cache(maxsize=64)
def _cached_source_option_rows(
    source_root_text: str,
    manifest_signature: tuple[int, int] | None,
    result_signature: tuple[int, int] | None,
    engine_result_signature: tuple[int, int] | None,
    metadata_signature: tuple[int, int] | None,
    campaign_name: str,
    tool: str,
    refresh_window: int,
) -> list[dict[str, Any]]:
    """Cache path-only discovery by manifest revisions and a short refresh window."""
    source_root = Path(source_root_text)
    row = {"run_dir": source_root_text, "campaign_name": campaign_name, "tool": tool}
    options = discover_source_options(row)
    serialized: list[dict[str, Any]] = []
    for option in options:
        entry = {key: value for key, value in option.items() if key not in {"trajectory_path", "topology_paths"}}
        entry["trajectory_relative_path"] = Path(option["trajectory_path"]).relative_to(source_root).as_posix()
        entry["topology_relative_paths"] = [
            Path(path).relative_to(source_root).as_posix() for path in option.get("topology_paths", [])
        ]
        serialized.append(entry)
    return serialized


def source_options_for_job(job: dict[str, Any]) -> list[dict[str, Any]]:
    source_root = Path(str(job.get("run_dir") or "")).expanduser().resolve(strict=True)

    def signature(path: Path) -> tuple[int, int] | None:
        try:
            info = path.stat()
            return info.st_mtime_ns, info.st_size
        except OSError:
            return None

    study_path = source_root / "artifacts" / "md" / "study.json"
    result_path = source_root / "result.json"
    engine_result_path = source_root / "artifacts" / "md" / "result.json"
    metadata_path = source_root / "metadata.json"
    records = _cached_source_option_rows(
        str(source_root), signature(study_path), signature(result_path), signature(engine_result_path), signature(metadata_path),
        str(job.get("campaign_name") or ""), str(job.get("tool") or ""), int(monotonic() // 45),
    )
    output = []
    for record in records:
        option = deepcopy(record)
        option["trajectory_path"] = _safe_run_file(source_root, record["trajectory_relative_path"])
        option["topology_paths"] = [
            path for relative in record.get("topology_relative_paths", [])
            if (path := _safe_run_file(source_root, relative)) is not None
        ]
        if option["trajectory_path"] is not None and option["topology_paths"]:
            output.append(option)
    return output


def md_source_options_for_job(job: dict[str, Any], user: dict[str, Any]) -> dict[str, Any]:
    """Return safe, serializable options for an authorized source MD job.

    Paths are run-relative rather than filesystem paths so an authenticated
    peer API can present these choices without transferring coordinate data.
    Callers still submit the owning job and exact relative paths back to the
    owner workstation for execution.
    """
    from mn_molecular_design_studio.auth import require_job_access
    from mn_molecular_design_studio.engine.workflow_engine.runtime import runs_root
    from mn_molecular_design_studio.job_catalog import get_job_access_record

    group = str(job.get("task_group") or "")
    run_id = str(job.get("run_id") or "")
    if group != "ligand-md" or not run_id:
        raise ValueError("The source must be a cataloged ligand-md job.")
    record = get_job_access_record(group, run_id)
    if not record:
        raise PermissionError("MD source job is not available in the job catalog.")
    require_job_access(user, record)
    if str(record.get("project_id") or "") != str(job.get("project_id") or ""):
        raise PermissionError("MD source job project does not match its access record.")
    source_root = Path(str(job.get("run_dir") or "")).expanduser().resolve(strict=True)
    managed_root = runs_root().expanduser().resolve(strict=True)
    try:
        relative_source = source_root.relative_to(managed_root)
    except ValueError as exc:
        raise ValueError("MD source job must be inside managed Results.") from exc
    if len(relative_source.parts) != 2:
        raise ValueError("MD source must identify one managed Results job directory.")
    if not source_root.is_dir():
        raise ValueError("MD source job Results directory is unavailable.")
    metadata = _read_json(source_root / "metadata.json")
    if str(metadata.get("status") or job.get("status") or "").lower() not in {"completed", "succeeded"}:
        raise ValueError("MD source options are available only for completed jobs.")

    safe_options = []
    for option in source_options_for_job({**job, "run_dir": str(source_root)}):
        topology_paths = option.get("topology_paths") or []
        trajectory = Path(option["trajectory_path"]).resolve(strict=True)
        try:
            trajectory_rel = trajectory.relative_to(source_root).as_posix()
        except ValueError:
            continue
        study = option.get("study") if isinstance(option.get("study"), dict) else {}
        identity_keys = (
            "study_id", "compound_id", "compound_name", "target_pdb_id", "target_receptor",
            "source_pose_id", "source_pose_rank", "source_tool", "ligand_resname",
            "identity_status", "selection_status",
        )
        for topology_path in topology_paths:
            topology = Path(topology_path).resolve(strict=True)
            try:
                topology_rel = topology.relative_to(source_root).as_posix()
            except ValueError:
                continue
            safe_options.append({
                "option_id": f"{option['option_id']}|topology:{topology_rel}",
                "label": f"{option['label']} · topology {topology_rel}",
                "study": {key: study[key] for key in identity_keys if key in study and study[key] is not None},
                "study_id": str(study.get("study_id") or "") or None,
                "segment": dict(option.get("segment") or {}),
                "trajectory_relative_path": trajectory_rel,
                "topology_relative_path": topology_rel,
                "source_result_path": str(option.get("source_result_path") or ""),
                "lineage_known": bool(option.get("lineage_known")),
            })
    return {
        "task_group": group,
        "run_id": run_id,
        "project_id": str(record.get("project_id") or ""),
        "owner_id": str(record.get("owner_id") or ""),
        "source_label": str(job.get("campaign_name") or job.get("display_tool") or job.get("tool") or run_id),
        "source_options": safe_options,
    }
