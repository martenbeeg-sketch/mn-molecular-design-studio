"""Portable native ligand contacts, indexed by verified receptor numbering."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import re

from .ligand_pose_contacts import protein_atom_region

TOOL = "native_ligand_interactions"
PROFILE = "native_interaction_profile"
TYPES = ("hydrogen_bond", "hydrophobic", "salt_bridge")
METRICS = (
    ("reference_contact_coverage", "Reference contact coverage", "fraction"),
    ("reference_interaction_similarity", "Interaction similarity to reference", "fraction"),
    ("reference_hbond_recovery", "Reference H-bonds recovered", "fraction"),
    ("reference_hbond_matches", "Shared reference H-bonds", "count"),
    ("reference_contacts_matched", "Shared contact residues", "count"),
    ("reference_interactions_matched", "Shared typed interactions", "count"),
)


def _file(directory, name):
    from .md_artifacts import safe_artifact_path

    path = safe_artifact_path(directory, name)
    if path.stat().st_size > 32 * 1024 * 1024:
        raise ValueError("The interaction report is too large to read as a single reference.")
    return path


def read_profile(directory, item, *, numbering=None):
    """Deduplicate atom pairs. Proximity is measured separately from typed interactions."""
    folder = "artifacts/analysis/" + item["id"] + "/"
    report = json.loads(_file(directory, folder + "ligand_interactions.json").read_bytes())
    if report.get("input_type") != "pose" or report.get("method_version") != 1:
        raise ValueError("Use a native single-pose interaction analysis.")
    methods = report["methods"]
    if not methods.get("contact"):
        raise ValueError("This pose has no contact measurement.")
    author = (directory / folder / "author_contacts.csv").exists()
    filename = "author_contacts.csv" if author else "ligand_atom_pairs.csv"
    # Without a verified author map, only compare on the identical receptor.
    digest = item.get("verified_pose_frame_receptor_sha256") or item.get("receptor_digest")
    if author:
        digest = (numbering or {}).get("reference_sha256")
    contacts, interactions = set(), set()
    with _file(directory, folder + filename).open(newline="") as stream:
        reader = csv.DictReader(stream)
        if not {"interaction", "protein_residue", "protein_atom"} <= set(reader.fieldnames or ()):
            raise ValueError("This analysis has no readable atom-pair table.")
        for row in reader:
            kind = row["interaction"]
            if kind not in ("contact", *TYPES):
                continue
            residue = row["author_residue" if author else "protein_residue"]
            if not residue or not row["protein_atom"]:
                raise ValueError("A reported interaction could not be assigned to a residue.")
            if author:
                current = row["author_reference_sha256"]
                if digest is not None and digest != current:
                    raise ValueError("Inconsistent author numbering in this interaction report.")
                digest = current
            if kind == "contact":
                contacts.add(residue)
            else:
                interactions.add((residue, protein_atom_region(row["protein_atom"]), kind))
    if not isinstance(digest, str) or not re.fullmatch("[0-9a-f]{64}", digest):
        raise ValueError("This analysis has no verified reference receptor.")
    return {"version": 1, "numbering": "author" if author else "receptor", "sha256": digest,
            "types": [key for key in TYPES if methods.get(key)], "contacts": sorted(contacts),
            "interactions": [list(x) for x in sorted(interactions)]}


def capture(directory, item, metadata, *, numbering=None):
    """Carry measured contacts with each pose when worker-local analysis files stay behind."""
    metadata.pop(PROFILE, None)
    try:
        metadata[PROFILE] = read_profile(directory, item, numbering=numbering)
        metadata.pop("interaction_profile_error", None)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        # Keep the original result available even when comparison is not possible.
        metadata["interaction_profile_error"] = str(exc)


def restore_profiles(rows, user, project_id):
    """Reuse verified local reports from older saved assessments without changing the saved run."""
    from collections import defaultdict
    from . import scope_reports
    from .cluster.config import identity
    from .molecular_database_results import _authorized_run
    from .runtime import runs_root

    batches = defaultdict(dict)
    for index, row in enumerate(rows):
        meta = row["raw_metadata"]
        if (PROFILE in meta or not meta.get("screening_input") or not meta.get("shortlist_pose_id")
                or not meta.get("docking_pose_locator")):
            continue
        match = re.fullmatch(r"cluster://([\w-]+)/(analysis|ligand-docking)/([\w-]+)/(artifacts/"
                             r"(?:assessment/artifacts/)?steps/rosetta_fastrelax/artifacts/analysis/"
                             r"item_\d+/refined_complex\.pdb)", meta.get("worker_structure") or "")
        if not match:
            continue
        node, group, run_id, refined = match.groups()
        batch = batches[node, group, run_id]
        pose = meta["shortlist_pose_id"]
        source = dict(group=group, run=run_id, refined=refined)
        evidence = dict(pose=json.dumps(meta["docking_pose_locator"]), details=json.dumps(row["metrics"]))
        batch[pose] = (index, source, evidence) if pose not in batch else None

    for (node, group, run_id), batch in batches.items():
        if node != identity():
            continue
        try:
            root, _, _, _, project = _authorized_run(Path(runs_root()) / group / run_id, user)
            if project != project_id:
                continue
            base = root / "artifacts"
            if group == "ligand-docking":
                base = base / "assessment/artifacts"
            wanted = {k: v for k, v in batch.items() if v}
            for index, (info, _, _) in scope_reports._batch(base / "steps" / TOOL / "artifacts", wanted):
                labels = info["labels"]
                if not info["reference"] or any(r not in labels for r, _, _ in info["hits"]):
                    continue
                row = rows[index]
                types = [k for k in TYPES if row["metrics"].get(f"native_ligand_{k}_residues") is not None]
                row["raw_metadata"][PROFILE] = {
                    "version": 1, "numbering": "author", "sha256": info["reference"], "types": types,
                    "contacts": sorted({labels[r] for r, k, _ in info["hits"] if k == "contact"}),
                    "interactions": sorted([labels[r], part, k] for r, k, part in info["hits"] if k in types),
                }
        except (OSError, ValueError, KeyError, TypeError, csv.Error):
            # Unavailable evidence stays unmeasured and follows the review branch.
            continue


def saved_items(run_id, user, project_id):
    from .molecular_database_results import _authorized_run
    from .runtime import runs_root

    if not re.fullmatch(r"[a-zA-Z0-9_-]+", run_id or ""):
        raise ValueError("Choose a saved native interaction analysis.")
    root, _, _, _, project = _authorized_run(Path(runs_root()) / "analysis" / run_id, user)
    if project and project != project_id:
        raise PermissionError("Choose an analysis from this project.")
    manifest = json.loads(_file(root, "artifacts/analysis/batch_manifest.json").read_bytes())
    if manifest.get("tool") != TOOL:
        raise ValueError("Select Native Ligand Interactions for the reference.")
    status = json.loads(_file(root, "artifacts/analysis/batch_status.json").read_bytes())
    completed = {row["id"]: row.get("metrics", {}) for row in status["items"] if row["status"] == "completed"}
    items = {}
    for item in manifest["items"]:
        key = item["id"]
        if key in completed and re.fullmatch(r"item_[0-9]+", key):
            if key in items:
                raise ValueError("The selected report contains duplicate pose IDs.")
            items[key] = {**item, "reported_metrics": completed[key]}
    return root, items, project


def reference(params, user, project_id):
    """Re-authorize one immutable analysis item at execution, including Dataset visibility."""
    run_id, key = params["analysis_run"], params["analysis_item"]
    root, items, project = saved_items(run_id, user, project_id)
    if key not in items:
        raise ValueError("Select a completed reference pose from the saved analysis.")
    item = items[key]
    if not project:
        from .datasets import project_references
        from .molecular_database import MolecularDatabase

        database = MolecularDatabase()
        structure_id = item.get("model_id")
        molecule = database.accessible_structure_molecule_id(user, structure_id)
        record = database._complex_reference_structure(user, molecule, structure_id)
        group = record["group"]
        if (record["digest"] != item.get("source_structure_digest")
                or project_id not in {group.get("project_id"), *project_references(group)}):
            raise PermissionError("Link the reference Dataset to this project and choose its matching analysis.")
    from .scope_reports import _pairs

    # Apply the same coordinate, atom-pair, mapping and count checks as the Data Browser.
    _pairs(root / "artifacts", item, item["reported_metrics"])
    profile = read_profile(root, item)
    if not profile["contacts"] or not profile["interactions"]:
        raise ValueError("Choose a reference with both contact residues and typed interactions.")
    receipt = {"run": run_id, "item": key, "ligand_sha256": item["ligand_pose_digest"],
               "receptor_sha256": item["receptor_digest"], "profile": profile}
    if not all(re.fullmatch(r"[a-f0-9]{64}", digest or "") for digest in
               (receipt["ligand_sha256"], receipt["receptor_sha256"])):
        raise ValueError("This result lacks the exact analyzed ligand or receptor identity.")
    signature = hashlib.sha256(json.dumps(receipt, sort_keys=True).encode()).hexdigest()
    if params.get("profile_digest") and params["profile_digest"] != signature:
        raise ValueError("The saved reference changed. Review and reselect the reference pose.")
    return {**receipt, "digest": signature}


def compare(rows, receipt):
    """Measure without changing the pose, ranking or existing contact rules."""
    reference = receipt["profile"]
    contacts = set(reference["contacts"])
    typed = {tuple(x) for x in reference["interactions"]}
    bonds = {x for x in typed if x[2] == "hydrogen_bond"}
    for row in rows:
        meta, metrics = row["raw_metadata"], row["metrics"]
        for field, _, _ in METRICS:
            metrics.pop(field, None)
        source = meta.get(PROFILE)
        detail = {k: receipt[k] for k in ("run", "item", "digest")}
        meta["interaction_comparison"] = detail
        if not source:
            detail["issue"] = "No native interaction profile. Assess the original poses with Native enabled."
        elif any(source.get(k) != reference[k] for k in ("version", "numbering", "sha256")):
            detail["issue"] = "Reference and pose do not share verified receptor numbering."
        elif source["types"] != reference["types"]:
            detail["issue"] = "The native analyses measured different interaction types."
        else:
            shared = contacts.intersection(source["contacts"])
            observed = {tuple(x) for x in source["interactions"]}
            matches = typed & observed
            union = typed | observed
            metrics.update(reference_contact_coverage=len(shared) / len(contacts),
                           reference_contacts_matched=len(shared),
                           reference_interaction_similarity=len(matches) / len(union),
                           reference_interactions_matched=len(matches))
            if "hydrogen_bond" in reference["types"]:
                metrics["reference_hbond_matches"] = len(bonds & observed)
                if bonds:
                    metrics["reference_hbond_recovery"] = len(bonds & observed) / len(bonds)
            detail.update(reference_contacts=len(contacts), interaction_union=len(union),
                          reference_hbonds=len(bonds), missing_interactions=sorted(typed - observed))
        yield row


def write_report(destination, rows):
    """Keep the original comparison available after redocking replaces the candidate poses."""
    measurements = [name for name, _, _ in METRICS] + [
        "shortlist_target_direct_hbond_residues", "posebusters_failed_test_count",
        "rosetta_ligand_interface_reu", "pharmit_fraction_matched",
    ]
    details = ["reference_contacts", "interaction_union", "reference_hbonds", "issue"]
    fields = ["compound_id", "candidate_id", "reference_run", "reference_item", "reference_digest",
              "docking_score", *measurements, *details, "missing_interactions"]
    with destination.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            meta, metrics = row["raw_metadata"], row["metrics"]
            trace = meta["interaction_comparison"]
            writer.writerow({
                "compound_id": meta.get("compound_id"), "candidate_id": row["candidate_id"],
                "reference_run": trace["run"], "reference_item": trace["item"], "reference_digest": trace["digest"],
                "docking_score": meta.get("shortlist_docking_score"),
                **{name: metrics.get(name) for name in measurements},
                **{name: trace.get(name) for name in details},
                "missing_interactions": " | ".join(" ".join(hit) for hit in trace.get("missing_interactions", [])),
            })
