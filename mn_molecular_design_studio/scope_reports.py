"""Portable native interaction evidence for registered screens.

The campaign workstation publishes a small list of exact analysis references.
Each worker can then retain the measured subset of its own batches, including
the coordinates used by the contact engine. No worker path is opened by the UI.
"""
from __future__ import annotations

import csv
from collections import defaultdict
import io
import json
import logging
from pathlib import Path
import re

from . import analysis_files as files, screening_index as index

METHOD = "native_ligand_interactions"
COUNTS = ("contact", "hydrogen_bond", "hydrophobic", "salt_bridge")
_LOG = logging.getLogger(__name__)


def _encode(value):
    return json.dumps(value, separators=(",", ":"), sort_keys=True).encode()


def keys(item, facts):
    identity = files.screen_key(item, facts)
    return files.key("assessment-sources-v1", identity), files.key("native-contacts-v1", identity)


def _read(path):
    if path.resolve() != path or path.stat().st_size > files.MAX_MEMBER:
        raise ValueError("Invalid assessment file")
    return path.read_bytes()


def _counts(metrics):
    return {k: int(float(metrics[f"native_ligand_{k}_residues"])) for k in COUNTS
            if metrics.get(f"native_ligand_{k}_residues") is not None}


def _sources(item):
    """Do not propagate the unregistered part of a larger upstream screen."""
    with index._open(item) as db:
        index._check(db, item)
        rows = {r["candidate"]: r for r in db.execute(
            "SELECT candidate,compound,smiles,details,pose FROM candidates "
            "WHERE json_extract(details,'$.native_ligand_contact_residues') IS NOT NULL")}
    if not rows:
        return {}
    result = {}
    with item.files[1].open(encoding="utf-8") as stream:
        for line in stream:
            record = json.loads(line)
            candidate = record["candidate_id"]
            row = rows.get(candidate)
            if row is None:
                continue
            raw = record["raw_metadata"]
            locator = raw.get("docking_pose_locator")
            if (index._identity(raw) != (row["compound"], row["smiles"]) or not locator
                    or json.loads(row["pose"]) != locator or candidate in result):
                raise ValueError("Assessment does not match the registered pose")
            uri = str(raw.get("worker_structure") or "")
            match = re.fullmatch(r"cluster://([\w-]+)/(ligand-docking|analysis)/([\w-]+)/(artifacts/"
                                 r"(?:assessment/artifacts/)?steps/rosetta_fastrelax/artifacts/analysis/"
                                 r"item_\d+/refined_complex\.pdb)", uri)
            if match and raw.get("shortlist_pose_id"):
                node, group, run, refined = match.groups()
                result[candidate] = dict(node=node, group=group, run=run, refined=refined,
                                         pose_id=raw["shortlist_pose_id"])
    if index._signature(item.path, item.files) != item.signature:
        raise ValueError("Assessment changed during retention")
    return result


def _pairs(artifacts, manifest, metrics):
    from .ligand_pose_contacts import protein_atom_region
    from .md_atom_interactions import INTERACTIONS

    identifier = manifest["id"]
    if not re.fullmatch(r"item_\d+", identifier):
        raise ValueError("Invalid assessment item")
    folder = artifacts / "analysis" / identifier
    coordinates = _read(artifacts / "input" / identifier / "analyzed_complex.pdb")
    if files.sha(coordinates) != manifest["structure_digest"]:
        raise ValueError("Analysis coordinate digest mismatch")
    pairs = _read(folder / "ligand_atom_pairs.csv")
    reader = csv.DictReader(io.StringIO(pairs.decode()))
    if not {"interaction", "protein_residue", "protein_atom", "ligand_atom"} <= set(reader.fieldnames or ()):
        raise ValueError("Missing interaction columns")
    rows = list(reader)
    if len(rows) > 20000:
        raise ValueError("Interaction report exceeds the viewer limit")
    labels, reference, label = {}, "", ""
    author = folder / "author_contacts.csv"
    if author.is_file():
        mapped = csv.DictReader(io.StringIO(_read(author).decode()))
        for source, entry in zip(rows, mapped, strict=True):
            if any(entry.get(k) != v for k, v in source.items()):
                raise ValueError("Author numbering does not match reported contacts")
            if entry.get("author_residue"):
                residue = source["protein_residue"]
                reference = reference or entry["author_reference_sha256"]
                label = label or entry["author_reference"]
                if (entry["analysis_residue"] != residue or not files.SHA.fullmatch(reference)
                        or reference != entry["author_reference_sha256"]
                        or labels.setdefault(residue, entry["author_residue"]) != entry["author_residue"]):
                    raise ValueError("Inconsistent author residue mapping")
    hits, counts = set(), defaultdict(set)
    for row in rows:
        residue, kind = row["protein_residue"], row["interaction"]
        if not residue or kind not in INTERACTIONS:
            raise ValueError("Invalid interaction")
        counts[kind].add(residue)
        hits.add((residue, kind, protein_atom_region(row["protein_atom"])))
    expected = _counts(metrics)
    if "contact" not in expected or any(len(counts[k]) != n for k, n in expected.items()):
        raise ValueError("Interaction counts disagree with the saved assessment")
    info = dict(hits=sorted(hits), labels=labels, reference=reference, label=label,
                smiles=manifest.get("smiles", ""), digest=manifest["structure_digest"], pairs=files.sha(pairs))
    return info, coordinates, pairs


def _batch(artifacts, wanted):
    """Join through normalized pose identity and the manifest, never batch offsets."""
    manifest = json.loads(_read(artifacts / "analysis/batch_manifest.json"))
    entries = defaultdict(list)
    for entry in manifest["items"]:
        if entry.get("structure_digest"):
            entries[entry["structure_digest"]].append(entry)
    normalized = artifacts / "normalized_candidates/candidates.jsonl"
    if normalized.resolve() != normalized:
        raise ValueError("Invalid normalized assessment")
    found = {}
    with normalized.open(encoding="utf-8") as stream:
        for line in stream:
            output = json.loads(line)
            raw = output["raw_metadata"]
            pose = raw.get("shortlist_pose_id")
            if pose not in wanted:
                continue
            candidate, source, row = wanted[pose]
            locator = json.loads(row["pose"])
            suffix = "/".join([source["group"], source["run"], source["refined"]])
            if (not locator or raw.get("docking_pose_locator") != locator
                    or raw.get("refined_complex_pdb") != "runs:///" + suffix
                    or _counts(output["metrics"]) != _counts(json.loads(row["details"]))):
                continue
            matches = [e for e in entries[raw["structure_digest"]]
                       if output["candidate_id"] == e["candidate_id"] + "_" + METHOD]
            if len(matches) == 1:
                if candidate in found:
                    raise ValueError("Ambiguous assessment")
                found[candidate] = matches[0], output["metrics"]
    for candidate, (entry, metrics) in found.items():
        try:
            yield candidate, _pairs(artifacts, entry, metrics)
        except (ValueError, KeyError, OSError, csv.Error):
            _LOG.warning("Cannot verify native report %s in %s", entry["id"], artifacts, exc_info=True)


def _members(item, sources, node):
    batches = defaultdict(dict)
    with index._open(item) as db:
        index._check(db, item)
        for candidate, source in sources.items():
            if source["node"] != node:
                continue
            group, run = source["group"], source["run"]
            if group not in ("analysis", "ligand-docking") or not re.fullmatch(r"[\w-]+", run):
                raise ValueError("Unsafe assessment reference")
            row = db.execute("SELECT pose,details FROM candidates WHERE candidate=?", (candidate,)).fetchone()
            if not row:
                raise ValueError("Unregistered candidate")
            batch = batches[group, run]
            if source["pose_id"] in batch:
                raise ValueError("Duplicate pose in assessment")
            batch[source["pose_id"]] = candidate, source, row
    records = {}
    for (group, run), wanted in batches.items():
        job = next(index._catalog({"role": "admin"}, {}, (group, run)), None)
        if not job or (job["owner_id"], job["project_id"] or "") != (item.owner, item.project):
            continue
        base = index.runs_root() / group / run / "artifacts"
        if group == "ligand-docking":
            base = base / "assessment/artifacts"
        try:
            for candidate, (info, pdb, pairs) in _batch(base / "steps" / METHOD / "artifacts", wanted):
                records[candidate] = info
                yield info["digest"], pdb, info["digest"]
                yield info["pairs"], pairs, info["pairs"]
        except (ValueError, KeyError, OSError, csv.Error):
            _LOG.warning("Could not verify native assessment in %s", run, exc_info=True)
    if records:
        yield "reports.json", _encode(records), None


def retain(root, node, item, facts):
    source_key, reports_key = keys(item, facts)
    target = files.location(root, node, reports_key)
    if files.receipt(target):
        return
    path = files.location(root, item.peer or node, source_key)
    if not files.receipt(path) and not item.peer and item.files:
        sources = _sources(item)
        if sources:
            files.write(path, [("sources.json", _encode(sources), None)])
        else:
            return
    data = files.read(path, "sources.json")
    if data:
        files.write(target, _members(item, json.loads(data), node))


def archives(root, item, facts, local):
    """Called only for campaigns visible in the current request."""
    source_key, reports_key = keys(item, facts)
    source = files.read(files.location(root, item.peer or local, source_key), "sources.json")
    if not source:
        return
    sources = json.loads(source)
    for node in sorted({s["node"] for s in sources.values()}):
        path = files.location(root, node, reports_key)
        if marker := files.receipt(path):
            yield path, marker["sha256"], {k for k, v in sources.items() if v["node"] == node}


def read_report(path, info):
    pdb = (info.coordinates(path, info["digest"], info["digest"])
           if isinstance(info, files.Report) else files.read(path, info["digest"]))
    pairs = files.read(path, info["pairs"])
    if not pdb or not pairs or files.sha(pdb) != info["digest"] or files.sha(pairs) != info["pairs"]:
        raise ValueError("The saved interaction report cannot be verified")
    return pdb.decode(), pairs.decode()


def evaluation_files(run, candidate):
    """Verify the saved report against the exact analysis input without writing it."""
    artifacts = run.resolve() / "artifacts"
    metadata = candidate["raw_metadata"]
    manifest = json.loads(_read(artifacts / "analysis/batch_manifest.json"))
    matches = [e for e in manifest["items"] if e.get("structure_digest")
               and e["structure_digest"] == metadata.get("structure_digest")
               and e["candidate_id"] + "_" + METHOD == candidate["candidate_id"]]
    if len(matches) != 1:
        return None
    info, pdb, pairs = _pairs(artifacts, matches[0], candidate["metrics"])
    identifier = files.key("evaluation-native-v1", run.name, candidate["candidate_id"], info)
    return identifier, info, pdb, pairs


def retain_evaluation(root, run, candidate, *, representation=None, expected=None):
    """Keep new native reports portable alongside their existing observation."""
    from .cluster import config

    bundle = evaluation_files(run, candidate)
    if not bundle:
        return None
    identifier, info, pdb, pairs = bundle
    if expected and identifier != expected:
        raise ValueError("The interaction report changed. Review the selection again.")
    if files.receipt(files.location(root, config.identity(), identifier)):
        return identifier
    members = [(info["pairs"], pairs, info["pairs"])]
    if files.verified_coordinate(root, representation, info["digest"]) == pdb:
        identifier = files.key("shared-evaluation-v1", identifier)
        info = dict(info, coordinate_storage="representation")
    else:
        members.append((info["digest"], pdb, info["digest"]))
    members.append(("report.json", _encode(info), None))
    files.write(files.location(root, config.identity(), identifier), members)
    return identifier
