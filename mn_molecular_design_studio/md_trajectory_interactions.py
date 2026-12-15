"""Summarize optional interaction engines on an MD job's saved frames."""
from __future__ import annotations

import csv
import io
import json
from collections import Counter, defaultdict

from mn_molecular_design_studio.engine.workflow_engine.tools.md_contact_frames import frame_pdb
from mn_molecular_design_studio.ligand_pose_contacts import (
    POSE_METHODS, _external_kind, pose_atoms, pose_contacts, reported_residue,
)


CONTACT_COLUMNS = ("interaction_type", "protein_chain", "protein_residue_number", "protein_residue_name",
                   "distance_angstrom", "native_fields_json")


def contact_csv(rows):
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=CONTACT_COLUMNS, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def summarize(method, output, frames, *, archive=None):
    """Use unique residue/type events, with failed frames absent from the denominator."""
    series = []
    counts = Counter()
    endpoints = defaultdict(Counter)
    errors = []
    author_labels = frames.get("author_labels", {})
    template = (archive / "complex.pdb").read_text(encoding="utf-8") if archive is not None and method == "plip" else None
    for chunk in range((frames["count"] + frames["frames_per_chunk"] - 1) // frames["frames_per_chunk"]):
        filename = f"{chunk:06d}.json"
        scored = json.loads((output / filename).read_text(encoding="utf-8"))
        coordinates = json.loads((archive / filename).read_text(encoding="utf-8")) if template else None
        if coordinates is not None and [row["source_index"] for row in coordinates] != [row["source_index"] for row in scored]:
            raise ValueError("The method output does not match the saved trajectory frames.")
        for index, frame in enumerate(scored):
            if "error" in frame:
                errors.append({"source_index": frame["source_index"], "error": frame["error"]})
                continue
            events, pairs = set(), set()
            for row in frame["contacts"]:
                residue = reported_residue(method, row)
                if not residue:
                    continue
                residue = author_labels.get(residue, residue)
                kind = _external_kind(row["interaction_type"])
                events.add((residue, kind))
                if method != "plip":
                    native = json.loads(row.get("native_fields_json") or "{}")
                    if native.get("ligand_atom") and native.get("protein_atom"):
                        pairs.add((residue, kind, native["ligand_atom"], native["protein_atom"]))
            if coordinates is not None and frame["contacts"]:
                atoms = pose_atoms(frame_pdb(template, coordinates[index]))
                hits = pose_contacts(method, contact_csv(frame["contacts"]), atoms, plip_archive_order=True)
                pairs.update((author_labels.get(hit.residue, hit.residue), hit.kind, hit.ligand_atom, hit.protein_atom)
                             for hit in hits if hit.endpoints)
            for residue, kind, ligand, protein in pairs:
                endpoints[residue, kind][ligand, protein] += 1
            counts.update(events)
            series.append({"source_index": frame["source_index"], "time_ns": frame["time_ns"],
                           "counts": Counter(kind for _, kind in events)})
    if len(errors) + len(series) != frames["count"]:
        raise ValueError("The method did not return a result for each requested frame.")
    kinds = sorted({kind for _, kind in counts})
    residues = defaultdict(lambda: {"atom_endpoints": {}})
    for (residue, kind), count in sorted(counts.items()):
        row = residues[residue]
        if "residue" not in row:
            row.update({name + "_occupancy": 0.0 for name in kinds})
        row["residue"] = residue
        row[kind + "_occupancy"] = count / len(series)
        if endpoints[residue, kind]:
            ligand, protein = min(endpoints[residue, kind],
                                  key=lambda pair: (-endpoints[residue, kind][pair], pair))
            row["atom_endpoints"][kind] = {"ligand_atom": ligand, "protein_atom": protein}
    with (output / "timeseries.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["source_index", "time_ns", *kinds])
        writer.writeheader()
        for point in series:
            writer.writerow({"source_index": point["source_index"], "time_ns": point["time_ns"],
                             **{kind: point["counts"][kind] for kind in kinds}})
    report = {
        "method": method,
        "method_version": 1,
        "analysis_window": {"analyzed_frames": len(series), "requested_frames": frames["count"]},
        "methods": {kind: f"{POSE_METHODS[method]} on dry trajectory frames" for kind in kinds},
        "contacts": {"residues": list(residues.values())},
        "failed_frames": errors,
    }
    (output / "report.json").write_text(json.dumps(report), encoding="utf-8")
    return report["analysis_window"]


def run_methods(job_dir, summary, methods, *, cpu_cores):
    from mn_molecular_design_studio.engine.workflow_engine.core.docker_runner import run_docker_job
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json
    from mn_molecular_design_studio.quality_tools import TOOLS

    archive = summary.get("interaction_frames") or {}
    settings = read_json(job_dir / "metadata.json")
    allocation = settings.get("resource_allocation") or settings.get("resource_request") or {}
    workers = min(cpu_cores, int(allocation.get("cpu_cores") or cpu_cores), archive.get("frames_per_chunk") or 1)
    results = {}
    for method in methods:
        relative = f"artifacts/md_analysis/{method}"
        result = {"directory": relative, "image": TOOLS[method]["image"]}
        results[method] = result
        if not archive.get("count"):
            result["error"] = archive.get("error") or "The analysis did not save frame coordinates."
            continue
        try:
            status = run_docker_job(
                job_dir, {"image": result["image"], "entrypoint": "python3" if method == "plip" else "python"},
                ["/work/artifacts/input/md_frame_interactions.py", method, "/work/" + archive["directory"],
                 "/work/" + relative, str(workers)], gpu_device="none", append_logs=True, use_host_user=True,
                environment={key: "1" for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                                                  "NUMEXPR_NUM_THREADS")},
            )
            if status:
                raise ValueError(f"{POSE_METHODS[method]} exited with code {status}. See the job log.")
            result.update(summarize(method, job_dir / relative, archive, archive=job_dir / archive["directory"]))
        except (OSError, ValueError, RuntimeError) as exc:
            result["error"] = str(exc)
    return results
