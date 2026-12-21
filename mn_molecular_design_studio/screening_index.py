"""Rebuildable local indexes of terminal screening results, separate from Library admission.

One atomic SQLite file per campaign. Readers require a current authorized catalog
entry, matching run ownership and unchanged source files. No copied structures.
"""
from __future__ import annotations

import argparse
from contextlib import closing
import csv
from dataclasses import dataclass
import hashlib
import json
import logging
import os
from pathlib import Path
import sqlite3
import tempfile

from . import auth, job_catalog
from .runtime import app_home, runs_root
from .workspace import is_studio_job

_LOG = logging.getLogger(__name__)
_VERSION = 4
_DISPLAY_METRICS = (
    "pose_engine", "analysis_status", "qc_status", "shortlist_status", "prediction_iptm",
    "prediction_best_score_kcal_mol", "prediction_estimated_dg_reu", "rosetta_ligand_interface_reu",
    "native_ligand_contact_residues", "native_ligand_hydrogen_bond_residues",
    "native_ligand_hydrophobic_residues", "native_ligand_salt_bridge_residues",
    "shortlist_preferred_contacts_matched", "shortlist_target_contacts_passed",
)
_SCHEMA = """
CREATE TABLE candidates (
    candidate TEXT PRIMARY KEY, compound TEXT NOT NULL, name TEXT, smiles TEXT,
    engine TEXT NOT NULL, status TEXT NOT NULL, details TEXT NOT NULL, pose TEXT NOT NULL
);
CREATE TABLE receipt (signature TEXT PRIMARY KEY, summary TEXT NOT NULL);
"""


@dataclass(frozen=True)
class Campaign:
    path: Path
    index: Path
    owner: str
    project: str
    title: str
    files: tuple[Path, ...]
    signature: str
    kind: str
    peer: str = ""
    automatic: bool = False

    @property
    def run(self):
        return self.path.name


def _json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _signature(path, files):
    stamps = []
    for file in files:
        if not file.resolve().is_relative_to(path):
            raise ValueError("Screening source outside its campaign")
        try:
            stat = file.stat()
            stamps.append((file.name, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns))
        except FileNotFoundError:
            stamps.append((file.name, None))
    return hashlib.sha256(json.dumps([_VERSION, str(path), stamps]).encode()).hexdigest()


def source(path, database_root, job=None):
    """Recognize downstream redocking, excluding training rounds and preliminary score screens."""
    path = Path(path)
    if path.parent.name != "campaign" or path.resolve() != runs_root() / "campaign" / path.name:
        return None
    artifacts = path / "artifacts"
    table = artifacts / "paired_pose_assessment.csv"
    graph = path / "graph_snapshot.json"
    if not graph.is_file() or graph.resolve().parent != path:
        if table.is_file():
            raise ValueError("Missing or unsafe graph snapshot for paired results")
        return None
    meta, marker = path / "metadata.json", path / "molecular_design_studio.json"
    if any(p.resolve().parent != path for p in (meta, marker)) or not is_studio_job(path):
        return None
    data = _json(meta)
    if (data.get("job_type") != "visual_pipeline" or data.get("status") != "completed"
            or data.get("hidden") or data.get("success") is False):
        return None
    nodes = _json(graph)["nodes"]
    kinds = {node["data"]["kind"] for node in nodes}
    outputs = [node["data"].get("params") or {} for node in nodes if node["data"]["kind"] == "results"]
    # A combined export is indivisible. A disabled output must stay private to Results.
    automatic = bool(outputs) and all(p.get("publish_screening") is True for p in outputs)
    if "tile_pose_redocking" in kinds:
        kind = "redocking"
    elif "tile_hybrid_pose_assessment" in kinds:
        kind = "paired"
    elif "docked_pose_assess" in kinds and "docked_pose_rank" in kinds:
        table = artifacts / "docked_pose_shortlist.csv"
        kind = "contacts"
    else:
        return None
    studio = _json(marker) if marker.exists() else {}
    owner = studio.get("studio_owner_id", data.get("studio_owner_id")) or ""
    project = studio.get("project_id", data.get("studio_project_id")) or ""
    if (not owner or data.get("run_id") != path.name or data.get("task_group") != "campaign"
            or (data.get("studio_owner_id", owner) or "") != owner
            or (data.get("studio_project_id", project) or "") != project
            or job and (owner != job["owner_id"] or project != (job["project_id"] or ""))):
        raise ValueError("Unresolved campaign identity or ownership")
    inputs = sorted((artifacts / "pipeline_inputs/compounds").glob("*.json"))
    files = (table, artifacts / "normalized_candidates/candidates.jsonl",
             path / "graph_execution.json", graph, meta, marker, *inputs)
    index = Path(database_root) / "screening" / (hashlib.sha256(str(path).encode()).hexdigest() + ".sqlite3")
    return Campaign(path, index, owner, project, data.get("campaign_name") or path.name,
                    files, _signature(path, files), kind, automatic=automatic)


def _graph_info(campaign):
    execution, snapshot = map(_json, campaign.files[2:4])
    nodes = snapshot["nodes"]
    outputs = [node for node in nodes if node["data"]["kind"] == "results"]
    targets = [node["data"].get("label") for node in nodes if node["data"]["kind"] == "target"]
    expected = sum(int(execution["nodes"][node["id"]]["candidate_count"]) for node in outputs)
    contacts = []
    for node in nodes:
        params = node["data"].get("params") or {}
        residue = (params.get("workflow_parameters") or {}).get("contact_residue")
        if residue:
            contacts.append({"residue": residue})
        for rule in params.get("target_contacts") or []:
            if isinstance(rule, dict):
                contacts.append({k: rule[k] for k in ("residue", "region", "mode", "interaction") if rule.get(k)})
    return dict(expected=expected, target=(targets[0] or "") if len(targets) == 1 else "", contacts=contacts)


def _identity(raw):
    smiles = raw.get("ligand_smiles") or ""
    if isinstance(smiles, list) and len(smiles) == 1:
        smiles = smiles[0]
    if not raw.get("compound_id") or not isinstance(smiles, str) or not smiles:
        raise ValueError("Missing or ambiguous compound identity")
    return raw["compound_id"], smiles


def _validate_metrics(fields, metrics):
    # Retain supported assessment scalars even when the summary CSV omits a column.
    # Older exports can also contain measurements absent from normalized candidates.
    for name, value in metrics.items():
        if name.startswith(("native_ligand_", "posebusters_", "pharmit_", "rosetta_")) and isinstance(value, (str, float, int)):
            if name in fields and fields[name] != str(value):
                if not isinstance(value, (float, int)) or float(fields[name]) != value:
                    raise ValueError(f"Conflicting assessment field {name}")
            fields.setdefault(name, str(value))
    # CSV writers may turn integers into floats in columns with missing values.
    extra = {k for k in fields.keys() | metrics.keys()
             if k.endswith(("_side_chain_hydrogen_bond", "_vina_score", "_pose_id", "_assessment_run"))}
    for name in (*_DISPLAY_METRICS, *extra):
        value = metrics.get(name)
        saved = fields.get(name, "")
        if saved == str(value if value is not None else ""):
            continue
        if isinstance(value, (float, int)) and saved and float(saved) == value:
            continue
        raise ValueError(f"Conflicting assessment field {name}")


def _assessment_rows(campaign, connection):
    table, normalized = campaign.files[:2]
    # Never join on row positions, scores or IDs shared by multiple engines.
    connection.execute("CREATE TABLE evidence(id TEXT PRIMARY KEY, payload TEXT)")
    with table.open(encoding="utf-8-sig", newline="") as stream:
        connection.executemany("INSERT INTO evidence VALUES (?,?)", (
            (row["candidate_id"], json.dumps({k: v for k, v in row.items() if v}))
            for row in csv.DictReader(stream)))
    with normalized.open(encoding="utf-8") as stream:
        for line in stream:
            item = json.loads(line)
            raw = item["raw_metadata"]
            key = item["candidate_id"]
            # Ranked contact tables are exported before graph finalization namespaces the IDs.
            exported = raw.get("pipeline_original_candidate_id", key) if campaign.kind == "contacts" else key
            match = connection.execute("DELETE FROM evidence WHERE id=? RETURNING payload", (exported,)).fetchone()
            if not match:
                raise ValueError("Unmatched candidate in screening export")
            fields = json.loads(match[0])
            _validate_metrics(fields, item["metrics"])
            compound, smiles = _identity(raw)
            if compound != fields.get("compound_id") or not key:
                raise ValueError("Compound identity mismatch")
            locator = raw.get("docking_pose_locator") or {}
            for name in ("artifact", "workstation_id", "job_reference", "sha256"):
                if fields.pop("docking_" + name, None) != (locator.get(name) or None):
                    raise ValueError("Conflicting pose references")
            protocol = raw.get("shortlist_docking_protocol") or {}
            engine = fields.get("pose_engine") or protocol.get("engine") or item["source_tool"]
            if raw.get("shortlist_docking_score") is not None:
                fields["shortlist_docking_score"] = raw["shortlist_docking_score"]
                fields["score_units"] = protocol.get("units")
            fields["source_node"] = raw.get("pipeline_source_node")
            fields.pop("worker_structure", None)
            fields.pop("counter_worker_structure", None)
            yield (key, compound, raw.get("compound_name"), smiles, engine,
                   fields.get("analysis_status", "unknown"), json.dumps(fields), json.dumps(locator))
    if connection.execute("SELECT 1 FROM evidence LIMIT 1").fetchone():
        raise ValueError("Assessment contains unmatched rows")
    connection.execute("DROP TABLE evidence")


def _matching_rows(rows, identities, info):
    """Check the entire original export, but retain only the requested compounds."""
    total = matched = 0
    for row in rows:
        total += 1
        if (row[1], row[3]) in identities:
            matched += 1
            yield row
    if total != info["expected"] or not matched:
        raise ValueError(f"Expected {info['expected']} rows, found {total} and matched {matched}")
    info.update(source_rows=total, expected=matched)


def _build(campaign, connection, identities=None):
    connection.executescript(_SCHEMA)
    info = _graph_info(campaign)
    rows = _assessment_rows(campaign, connection)
    if identities is not None:
        if campaign.kind == "redocking":
            raise ValueError("A redocking comparison must contain the complete output")
        rows = _matching_rows(rows, identities, info)
    connection.executemany("INSERT INTO candidates VALUES (?,?,?,?,?,?,?,?)", rows)
    from .screening_sync import page_hashes
    info["pages"] = page_hashes(connection)
    connection.execute("CREATE INDEX by_compound ON candidates(compound, smiles)")
    total, measured, poses = connection.execute("""
        SELECT COUNT(*), SUM(status='measured'), SUM(pose!='{}') FROM candidates""").fetchone()
    if not total or total != info["expected"]:
        raise ValueError(f"Expected {info['expected']} rows but found {total}")
    identity = list(connection.execute("SELECT DISTINCT compound, smiles FROM candidates ORDER BY 1,2"))
    compounds = len(identity)
    digest = hashlib.sha256(json.dumps(identity).encode())
    input_sets = campaign.files[6:]
    if len(input_sets) == 1:
        from .ligand_compounds import load_compound_set

        saved = load_compound_set(input_sets[0])
        requested = {(r["compound_id"], r["smiles"]) for r in saved["compounds"]}
        if not requested.issuperset(identity):
            raise ValueError("Final compounds do not match the saved input")
        info.update(set_name=saved["name"], set_id=saved["compound_set_id"],
                    requested=len(requested), content_sha256=saved["content_sha256"])
    engines = dict(connection.execute("SELECT engine, COUNT(*) FROM candidates GROUP BY engine"))
    info["statuses"] = dict(connection.execute("SELECT status, COUNT(*) FROM candidates GROUP BY status"))
    info["coverage"] = dict(connection.execute(
        "SELECT engine, COUNT(*) FROM (SELECT DISTINCT engine, compound, smiles FROM candidates) GROUP BY engine"))
    info.update(compounds=compounds, cohort=digest.hexdigest(), measured=measured, poses=poses, engines=engines)
    connection.execute("INSERT INTO receipt VALUES (?,?)", (campaign.signature, json.dumps(info)))
    return info


def _open(campaign):
    db = sqlite3.connect(campaign.index.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    db.row_factory = sqlite3.Row
    return closing(db)


def summary(campaign):
    if not campaign.index.is_file():
        return None
    try:
        with _open(campaign) as db:
            row = db.execute("SELECT summary FROM receipt WHERE signature=?", (campaign.signature,)).fetchone()
            if row:
                info = json.loads(row[0])
                if db.execute("SELECT COUNT(*) FROM candidates").fetchone()[0] == info["expected"]:
                    return info
    except (sqlite3.Error, ValueError, KeyError):
        _LOG.warning("Invalid screening index for %s", campaign.run, exc_info=True)
    return None


def _identities(db):
    return {tuple(row) for row in db.execute("SELECT DISTINCT compound,smiles FROM candidates")}


def _previous_scope(campaign):
    # A refresh must never expand a previously limited import to an entire screen.
    with _open(campaign) as db:
        row = db.execute("SELECT summary FROM receipt").fetchone()
        if not row:
            raise ValueError("Missing previous screening receipt")
        info = json.loads(row[0])
        if "source_rows" in info:
            identities = _identities(db)
            if hashlib.sha256(json.dumps(sorted(identities)).encode()).hexdigest() != info["cohort"]:
                raise ValueError("Cannot verify the previous compound selection")
            return identities


def _retain(item, facts):
    """Retain this workstation's share. Missing files stay visible as pending."""
    from . import analysis_files
    from .cluster import config

    root = item.index.parents[3] if item.peer else item.index.parent.parent
    if not item.peer:
        folder = root / "screening/registered"
        folder.mkdir(parents=True, mode=0o700, exist_ok=True)
        marker = folder / (item.index.stem + ".json")
        entry = dict(run=item.run, title=item.title, owner=item.owner, project=item.project,
                     signature=item.signature, kind=item.kind)
        if not marker.is_file() or _json(marker) != entry:
            config.atomic_json(marker, entry)
    node = config.identity()
    from . import scope_reports
    try:
        scope_reports.retain(root, node, item, facts)
    except (OSError, ValueError, TypeError, KeyError, sqlite3.Error):
        _LOG.warning("Interaction report retention incomplete for %s", item.run, exc_info=True)
    path = analysis_files.location(root, node, analysis_files.screen_key(item, facts))
    if analysis_files.receipt(path) or node not in pose_sources(item):
        return
    try:
        analysis_files.save_poses(root, node, item, facts)
    except (OSError, ValueError, sqlite3.Error):
        _LOG.warning("Pose retention incomplete for %s; will retry", item.run, exc_info=True)


def pose_sources(item):
    with _open(item) as db:
        return {r[0] for r in db.execute(
            "SELECT DISTINCT json_extract(pose,'$.workstation_id') FROM candidates WHERE pose!='{}'")}


def pending_poses(root, item, facts):
    from . import analysis_files
    identifier = analysis_files.screen_key(item, facts)
    return {node for node in pose_sources(item)
            if not node or not analysis_files.receipt(analysis_files.location(root, node, identifier))}


def _retained_campaigns(root, user, filters):
    """Keep approved registrations when the producing Results directory is removed.

    Never override a current job's hidden flag or a change in owner/project.
    """
    folder = Path(root) / "screening/registered"
    if not folder.is_dir() or not job_catalog.catalog_path().is_file():
        return
    projects = auth.accessible_project_ids(user) if user.get("role") != "admin" else []
    with closing(sqlite3.connect(job_catalog.catalog_path().as_uri() + "?mode=ro", uri=True)) as db:
        for marker in folder.glob("*.json"):
            entry = _json(marker)
            run = entry["run"]
            if not run or Path(run).name != run or run in (".", ".."):
                continue
            path = runs_root() / "campaign" / run
            if (path.exists() or path.is_symlink() or marker.stem != hashlib.sha256(str(path).encode()).hexdigest()):
                continue
            owner, project = entry["owner"], entry["project"]
            job = db.execute("SELECT owner_id,project_id,hidden FROM jobs WHERE storage_root_id=? AND "
                             "task_group='campaign' AND run_id=?", (job_catalog._root_id(runs_root()), run)).fetchone()
            if job and (job[2] or (job[0], job[1] or "") != (owner, project)):
                continue
            if filters.get("project_id") and project != filters["project_id"]:
                continue
            if filters.get("scope") == "mine" and (project or owner != user["id"]):
                continue
            acl = dict(owner_id=owner, project_id=project)
            if user.get("role") != "admin" and not auth.job_in_scope(acl, user["id"], projects):
                continue
            item = Campaign(path, folder.parent / (marker.stem + ".sqlite3"), owner, project, entry["title"],
                            (), entry["signature"], entry["kind"])
            info = summary(item)
            if info:
                yield item, info


def registered_pose(user, run, candidate, locator):
    """Authorize a current registration and exact row before reading a local copy."""
    return registered_poses(user, [(run, candidate, locator)])[0]


def registered_poses(user, requests):
    """Authorize a batch in one catalog pass and read each pose archive once."""
    from collections import defaultdict
    from . import analysis_files

    requested = defaultdict(lambda: defaultdict(list))
    for i, (run, candidate, locator) in enumerate(requests):
        requested[run][candidate].append((i, locator))
    files = defaultdict(dict)
    root = app_home() / "database"
    ready, _, evidence = campaigns(root, user, {})
    for item, facts in ready + evidence:
        wanted = requested.get(item.run)
        if not wanted:
            continue
        with _open(item) as db:
            _check(db, item)
            for candidate, raw in db.execute("SELECT candidate, pose FROM candidates "
                    "WHERE candidate IN (SELECT value FROM json_each(?))", (json.dumps(list(wanted)),)):
                for i, locator in wanted[candidate]:
                    if json.loads(raw) != locator:
                        continue
                    node, _, _, _ = analysis_files.pose_info(locator)
                    path = analysis_files.location(root, node, analysis_files.screen_key(item, facts))
                    files[path][i] = locator["sha256"]
    result = {}
    for path, keys in files.items():
        data = analysis_files.read_many(path, keys.values())
        for i, digest in keys.items():
            if digest in data and analysis_files.sha(data[digest]) != digest:
                raise ValueError("Saved pose digest mismatch")
            result[i] = data.get(digest)
    if len(result) != len(requests):
        raise PermissionError("Screening row is no longer available")
    return [result[i] for i in range(len(requests))]


def register_campaign(path, *, database_root=None, automatic=False, identities=None):
    campaign = source(Path(path), database_root or app_home() / "database")
    if not campaign or (automatic and not campaign.automatic and not campaign.index.exists()):
        return False
    current = summary(campaign)
    if current and (identities is None or "source_rows" not in current):
        _retain(campaign, current)
        return False
    if campaign.kind != "redocking" and campaign.index.exists():
        previous = _previous_scope(campaign)
        if current and previous is not None and identities <= previous:
            return False
        # Preserve any existing standalone registration or other linked sets.
        identities = previous | (identities or set()) if previous is not None else None
    campaign.index.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=campaign.index.parent) as temp:
        target = Path(temp) / "index.sqlite3"
        with closing(sqlite3.connect(target)) as db:
            with db:
                facts = _build(campaign, db, identities)
            db.execute("VACUUM")
        if _signature(campaign.path, campaign.files) != campaign.signature:
            raise ValueError("Campaign changed during registration")
        target.chmod(0o600)
        os.replace(target, campaign.index)
    _retain(campaign, facts)
    return True


def register_selection(items):
    """Link earlier observations only for the selected final compound identities."""
    if not items or len({(i.owner, i.project) for i in items}) != 1 or any(i.peer for i in items):
        raise ValueError("Choose local campaigns belonging to the same owner and project")
    identities = None
    for item in items:
        if item.kind == "redocking":
            register_campaign(item.path)
            with _open(item) as db:
                _check(db, item)
                found = _identities(db)
            if identities is not None and identities != found:
                raise ValueError("The selected redocking runs use different compounds")
            identities = found
    for item in items:
        if item.kind != "redocking":
            register_campaign(item.path, identities=identities)
    if any(not summary(item) for item in items):
        raise ValueError("The source changed during registration.")


def _catalog(user, filters, reference=None):
    """Read the current jobs ACL without reconciling, creating or updating the catalog."""
    path = job_catalog.catalog_path()
    if not path.is_file():
        return
    where = ["storage_root_id=?", "hidden=0", "status='completed'", "success IS NOT 0"]
    args = [job_catalog._root_id(runs_root())]
    if reference:
        where.extend(["task_group=?", "run_id=?"])
        args.extend(reference)
    else:
        where.extend(["task_group='campaign'", "job_type='visual_pipeline'", "capacity_parent=0"])
    if filters.get("project_id"):
        where.append("project_id=?")
        args.append(filters["project_id"])
    if filters.get("scope") == "mine":
        where.extend(["COALESCE(project_id,'')=''", "owner_id=?"])
        args.append(user["id"])
    sql = ("SELECT task_group, run_id, run_relative_path, owner_id, project_id FROM jobs WHERE "
           + " AND ".join(where) + " ORDER BY run_id DESC")
    with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True, timeout=2)) as db:
        db.row_factory = sqlite3.Row
        jobs = db.execute(sql, args).fetchall()
    projects = None
    for row in jobs:
        job = dict(row)
        if user.get("role") != "admin":
            if job["project_id"] and projects is None:
                projects = auth.accessible_project_ids(user)
            if not auth.job_in_scope(job, user.get("id"), projects or []):
                continue
        if (job["run_id"] not in ("", ".", "..") and Path(job["run_id"]).name == job["run_id"]
                and job["run_relative_path"] == f"{job['task_group']}/{job['run_id']}"):
            yield job


def campaigns(database_root, user, filters, *, include_peers=True):
    ready, pending, evidence = [], [], []
    for job in _catalog(user, filters):
        path = runs_root() / job["run_relative_path"]
        try:
            item = source(path, database_root, job)
            if not item:
                continue
            info = summary(item)
            if info:
                destination = ready if item.kind == "redocking" else evidence
                destination.append((item, info))
            elif item.automatic or item.index.exists():
                pending.append(item.run)
        except (OSError, ValueError, KeyError, TypeError, AttributeError, sqlite3.Error):
            _LOG.warning("Cannot verify screening campaign %s", job["run_id"], exc_info=True)
            pending.append(job["run_id"])
    for item, info in _retained_campaigns(database_root, user, filters):
        (ready if item.kind == "redocking" else evidence).append((item, info))
    if include_peers:
        from .screening_sync import visible_replicas
        for item, info in visible_replicas(database_root, user, filters):
            (ready if item.kind == "redocking" else evidence).append((item, info))
        ready.sort(key=lambda pair: pair[0].run, reverse=True)
    return ready, pending, evidence


def _check(db, campaign):
    if (not db.execute("SELECT 1 FROM receipt WHERE signature=?", (campaign.signature,)).fetchone()
            or (campaign.files and not campaign.peer and _signature(campaign.path, campaign.files) != campaign.signature)):
        raise ValueError("Screening results have changed")


def compounds(campaign, query="", *, offset=0, limit=20):
    with _open(campaign) as db:
        _check(db, campaign)
        where, params = "", ()
        if query:
            where = "WHERE instr(lower(compound),lower(?)) OR instr(lower(name),lower(?)) OR instr(smiles,?)"
            params = (query, query, query)
        sql = "SELECT DISTINCT compound, smiles FROM candidates " + where
        count = db.execute("SELECT COUNT(*) FROM (" + sql + ")", params).fetchone()[0]
        return count, [tuple(r) for r in db.execute(sql + " ORDER BY 1,2 LIMIT ? OFFSET ?", (*params, limit, offset))]


def comparison(group, identity):
    rows = []
    for campaign, info in group:
        with _open(campaign) as db:
            _check(db, campaign)
            for row in db.execute("SELECT * FROM candidates WHERE compound=? AND smiles=? ORDER BY engine, candidate",
                                  identity):
                rows.append({**dict(row), "run": campaign.run, "target": info["target"] or campaign.title,
                             "details": json.loads(row["details"]), "pose": json.loads(row["pose"])})
    return rows


def earlier_sources(campaign, evidence):
    return [(item, info) for item, info in evidence
            if (item.project, item.owner) == (campaign.project, campaign.owner)
            and item.run < campaign.run and item.kind in ("contacts", "paired")]


def earlier_interactions(campaign, evidence, identity):
    """Return saved analyses for this exact compound, keeping each original pose distinct."""
    with _open(campaign) as db:
        _check(db, campaign)
        if not db.execute("SELECT 1 FROM candidates WHERE compound=? AND smiles=?", identity).fetchone():
            return []
    sources = earlier_sources(campaign, evidence)
    rows = comparison(sources, identity)
    by_run = {item.run: info for item, info in sources}
    poses = {(r["run"], r["details"]["candidate_id"]) for r in rows}
    for row in rows:
        details = row["details"]
        facts = by_run[row["run"]]
        row["contacts"] = facts["contacts"]
        row["source_count"] = facts["compounds"]
        row["links"] = []
        # An explicit upstream run AND original pose ID are required to claim a
        # provenance link. Repeated compound identity alone only permits comparison.
        for key, reference in details.items():
            if not key.endswith("_assessment_run"):
                continue
            pose = details.get(key.removesuffix("_assessment_run") + "_pose_id")
            if pose and reference.startswith("campaign/") and (reference[9:], pose) in poses:
                row["links"].append((reference, pose))
    return rows


def pose_bytes(user, locator, remote=None):
    """Resolve the original pose only. Local and peer results must match its recorded SHA-256."""
    from .cluster import config

    from .analysis_files import pose_info
    node, group, run, relative = pose_info(locator)
    reference = locator["job_reference"]
    limit = 32 * 1024 * 1024
    if node == (config.home() / "node-id").read_text().strip():
        if not next(_catalog(user, {}, (group, run)), None):
            raise PermissionError("Pose job is unavailable")
        root = runs_root() / group / run
        file = (root / relative).resolve()
        if root.resolve() != root or not file.is_relative_to(root / "artifacts") or file.stat().st_size > limit:
            raise ValueError("Invalid pose file")
        with file.open("rb") as stream:
            data = stream.read(limit + 1)
    else:
        if not remote:
            raise PermissionError("The owning workstation is unavailable")
        data = remote(config.job_id(node, reference), relative)
        if data is None:
            return None
    if len(data) > limit or hashlib.sha256(data).hexdigest() != locator.get("sha256"):
        raise ValueError("Pose integrity check failed")
    return data


def retry_pending(root, pending):
    """Retry only identifiers from the caller's current authorized campaign list."""
    for run in pending:
        try:
            register_campaign(runs_root() / "campaign" / run, database_root=root)
        except Exception:
            _LOG.exception("Could not register %s", run)


def main():
    parser = argparse.ArgumentParser(description="Check local redocking and interaction indexes without changing Results.")
    parser.add_argument("--apply", action="store_true", help="Build missing or stale local indexes")
    parser.add_argument("--run", action="append", help="Explicit historical campaign run ID (repeat for linked analyses)")
    args = parser.parse_args()
    root = app_home() / "database"
    ready, pending, evidence = campaigns(root, {"role": "admin"}, {}, include_peers=False)
    if args.run:
        selected = set(args.run)
        items = [source(runs_root() / job["run_relative_path"], root, job)
                 for job in _catalog({"role": "admin"}, {}) if job["run_id"] in selected]
        if len(items) != len(selected) or not all(items):
            parser.error("Choose visible, completed local screening runs")
        pending = sorted(selected - {item.run for item, _ in ready + evidence})
    print(f"{len(ready)} redocking runs and {len(evidence)} analyses ready, {len(pending)} need attention")
    if not args.apply:
        for run in pending:
            print(run, "pending")
    else:
        if args.run:
            register_selection(items)
        else:
            retry_pending(root, pending)
        ready, pending, evidence = campaigns(root, {"role": "admin"}, {}, include_peers=False)
        if args.run:
            pending = sorted(set(args.run) - {item.run for item, _ in ready + evidence})
    for item, info in ready + evidence:
        print(item.run, info["compounds"], "compounds,", info["expected"], "rows,", info["measured"], "measured")
    return int(bool(pending))


if __name__ == "__main__":
    raise SystemExit(main())
