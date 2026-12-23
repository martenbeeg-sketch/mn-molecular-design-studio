"""Preserve individual Results records when collecting a set in the Data Browser."""
from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
import socket
from typing import TYPE_CHECKING

from . import molecular_database_ingest as ingest
from . import molecular_database_results as results
from .engine.workflow_engine.core.candidates import candidates_jsonl_path, read_candidates
from .molecular_database import MolecularDatabase, _id, _json, _now
from .result_evaluation_store import digest

if TYPE_CHECKING:
    from .result_peer import Job, Query


@dataclass(frozen=True)
class Source:
    run_dir: Path | None
    kind: str
    rows: list[dict]
    peer: Job | None = None
    saved_query: Query | None = None

    @property
    def location(self):
        return "cluster:" + self.peer.jid if self.peer else str(self.run_dir)

    @property
    def label(self):
        return f"{self.peer.name} · {self.peer.reference.split('/')[-1]}" if self.peer else self.run_dir.name

    def subset(self, order):
        if not order or any(type(i) is not int or not 0 <= i < len(self.rows) for i in order):
            raise ValueError("Choose records from this result.")
        return Source(self.run_dir, self.kind, [self.rows[i] for i in order], self.peer)


@dataclass
class Entry:
    identity: tuple
    record: dict
    tool: str
    metrics: dict
    context: dict
    candidate: dict = field(default_factory=dict)
    components: list = field(default_factory=list)

    @property
    def molecule(self):
        return "mol-" + ingest._canonical_fingerprint(self.record)[:32]


@dataclass
class Plan:
    source: Source
    owner: str
    project: str
    entries: list[Entry]
    group_id: str
    revision: str
    known: int
    exists: bool
    receptor: Path | None = None
    receptor_digest: str = ""
    analyses: list = field(default_factory=list)
    attached: int = 0
    previously_saved: int = 0
    unverified: bool = False

    @property
    def structures(self):
        return sum(len(e.record.get("files", [])) for e in self.entries)


class _Writer(MolecularDatabase):
    """Reuse the native group, target, file and observation writers in one transaction."""

    def __init__(self, database, connection):
        super().__init__(database.root)
        self._transaction = connection

    @contextmanager
    def connection(self):
        yield self._transaction


def _check_file(root, path):
    path = Path(path).resolve()
    if not path.is_relative_to(root) or not path.is_file() or not path.stat().st_size:
        raise ValueError("A required file is missing, empty or outside this run. No selection was saved.")
    return path


def _candidate_key(row):
    return str(row.get("candidate_id") or ""), results._candidate_model_id(row)


def _candidates(root, rows, *, prediction=False):
    from .database_outcomes import workflow_role
    from .cofolding_results import is_prediction_run

    _check_file(root, candidates_jsonl_path(root))
    metadata, inputs = ingest._read(root / "metadata.json"), ingest._read(root / "input.json")
    if ingest._analysis_only_workflow(root, metadata, inputs):
        raise ValueError("Save the original result to include this analysis.")
    mode = ingest._run_mode(root, metadata, inputs)
    is_prediction = prediction or is_prediction_run(metadata, inputs, {})
    wanted = {_candidate_key(row): row for row in rows}
    if len(wanted) != len(rows) or any(not k[0] for k in wanted):
        raise ValueError("Every selected candidate needs a distinct candidate and model identity.")
    found = {}
    for item in read_candidates(root):
        key = _candidate_key(item)
        if key in wanted:
            if key in found:
                raise ValueError("This run has ambiguous candidate and model identities.")
            found[key] = item
    if found.keys() != wanted.keys():
        raise ValueError("Some selected models are no longer available. Refresh Results.")
    for key, shown in wanted.items():
        item = found[key]
        if prediction:
            from .cofolding_results import presentation_candidate

            item = presentation_candidate(root, item, same_job_only=True)
        for name in ("complex_pdb", "binder_pdb", "binder_sequence", "sequence", "metrics"):
            if shown.get(name) != item.get(name):
                raise ValueError("A selected model changed. Refresh Results before saving.")
        raw = item.get("raw_metadata") or {}
        for path in (item.get("complex_pdb"), item.get("binder_pdb"), item.get("target_pdb"),
                     raw.get("generated_complex_pdb"), raw.get("validation_complex_pdb")):
            if path:
                resolved = ingest._path(path, root)
                if resolved is None:
                    raise ValueError("A model file is missing. Restore the original output before saving.")
                _check_file(root, resolved)
        original = ingest._record(item, root)
        record = results._candidate_for_explicit_selection(item, root, record=original) if original else None
        if not record or (item.get("complex_pdb") and
                          not any(f.get("source_file_field") == "complex_pdb" for f in record["files"])):
            raise ValueError("A selected candidate has no verified molecular identity or matching structure.")
        tool = item.get("source_tool") or "results_candidate"
        context = {"candidate_id": key[0], "model_id": key[1], "source_model_id": key[1],
                   "source_tool": tool, "source_stage": item.get("stage"),
                   "acceptance_status": ingest._candidate_acceptance_state(item),
                   "parent_ids": item.get("parent_ids") or item.get("parents") or [],
                   "binder_chains": item.get("binder_chains") or [], "target_chains": item.get("target_chains") or []}
        if is_prediction and not key[1]:
            from .cofolding_results import model_index

            index = model_index(item, -1)
            if index >= 0:
                context.update(model_id=str(index), source_model_id=str(index))
                for file in record["files"]:
                    file.update(candidate_model_id=str(index), source_model_id=str(index))
        generator, engine = results._candidate_engine_provenance(item)
        context.update(workflow_role=workflow_role(metadata, inputs, item,
                           mode="evaluation" if is_prediction else mode, prediction=is_prediction),
                       workflow_id=inputs.get("workflow") or metadata.get("workflow") or "",
                       generator_engine=generator, prediction_engine=engine or (tool if is_prediction else ""))
        yield Entry(key, record, tool, item.get("metrics") or {}, context, item, original["components"])


def _authorize(source, user):
    from .auth import require_project_access
    from .project_lifecycle import require_mutable_project

    if source.peer or source.run_dir is None:
        raise ValueError("Check this selection on its owning workstation.")
    if not user.get("id") or user.get("disabled"):
        raise PermissionError("Sign in to save results.")
    root, _, _, owner, project = results._authorized_run(source.run_dir, user)
    if owner != user["id"] and user.get("role") != "admin":
        raise PermissionError("Only the run owner or an administrator can save this selection.")
    require_project_access(user, project or None)
    if project:
        require_mutable_project(project)
    if not ingest._is_completed_success(ingest._read(root / "metadata.json"), ingest._read(root / "result.json")):
        raise ValueError("Only completed successful results can be saved here.")
    return root, owner, project


def review(source, user):
    """Read the authorized source again. A UI label or a row number alone is never sufficient."""
    root, owner, project = _authorize(source, user)
    if not source.rows:
        raise ValueError("No result records selected.")
    receptor = None
    if source.kind in ("candidate", "prediction"):
        entries = list(_candidates(root, source.rows, prediction=source.kind == "prediction"))
    elif source.kind in ("pose", "ranking"):
        from .result_registration_compounds import compounds

        entries, receptor = compounds(root, source)
    else:
        raise ValueError("This type of result cannot be collected here.")
    receptor_digest = ingest._file_sha256(receptor) if receptor else ""
    revision = digest([user["id"], owner, project, root.parent.name, root.name, source.kind, receptor_digest,
                       sorted((entry.identity, digest(vars(entry))) for entry in entries)])
    group_id = _id("result-set-", revision)
    return Plan(source, owner, project, entries, group_id, revision, 0, False, receptor, receptor_digest)


def preview(source, user, *, database=None):
    plan = review(source, user)
    root = source.run_dir.resolve()
    entries, group_id, receptor_digest = plan.entries, plan.group_id, plan.receptor_digest
    db = database or MolecularDatabase()
    ids = {e.molecule for e in entries}
    known = set()
    with db.connection() as conn:
        for row in conn.execute(
            "SELECT m.molecule_id,g.* FROM molecule_members m JOIN molecule_groups g ON g.id=m.group_id "
            "WHERE m.molecule_id IN (SELECT value FROM json_each(?))", (_json(list(ids)),)
        ):
            if db._can_read(row, user):
                known.add(row["molecule_id"])
        exists = bool(conn.execute("SELECT 1 FROM molecule_groups WHERE id=?", (group_id,)).fetchone())
        if exists:
            db._group(conn, group_id, user)
    from .result_registration_analysis import discover

    plan.known, plan.exists = len(known), exists
    with db.connection() as conn:
        covered = set()
        for row in conn.execute(
            "SELECT g.*,json_extract(s.provenance,'$.result_revision') AS result_revision "
            "FROM molecule_groups g JOIN molecule_sources s ON g.id=s.group_id "
            "WHERE json_extract(g.origin,'$.task_group')=? AND json_extract(g.origin,'$.run_id')=? "
            "AND json_extract(g.origin,'$.source_workstation')=? AND json_extract(g.origin,'$._replica_node') IS NULL "
            "AND json_extract(g.origin,'$.result_registration.kind')=?",
            (root.parent.name, root.name, socket.gethostname(), source.kind)):
            if db._can_read(row, user):
                covered.add(row["result_revision"])
        plan.previously_saved = sum(digest([receptor_digest, vars(e)]) in covered for e in entries)
    found = discover(plan, user)
    if found:
        with db.connection() as conn:
            attached = {row[0] for row in conn.execute(
                "SELECT json_extract(context,'$.result_analysis') FROM molecule_observations WHERE group_id=?",
                (group_id,))}
        plan.analyses = [item for item in found if item.key not in attached]
        plan.attached = len(found) - len(plan.analyses)
    return plan


def save(plan, user, name, *, evaluation=None, include_analyses=False, database=None):
    """Revalidate the entire selection, including file checksums and current project access."""
    from .database_actions_ui import read_only_workspace
    import os

    if read_only_workspace() or os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT"):
        raise PermissionError("This preview uses a read-only Data Browser.")
    database = database or MolecularDatabase()
    fresh = preview(plan.source, user, database=database)
    if fresh.revision != plan.revision:
        raise ValueError("The selected results changed. Reopen the preview.")
    from .result_registration_analysis import attach

    if include_analyses and {a.key for a in plan.analyses} != {a.key for a in fresh.analyses}:
        raise ValueError("The available analyses changed. Review them again before saving.")
    root = Path(fresh.source.run_dir).resolve()
    run = {"run_id": root.name, "task_group": root.parent.name, "project_id": fresh.project,
           "owner_id": fresh.owner, "source_workstation": socket.gethostname()}
    group = fresh.group_id
    receipt = {"version": 1, "kind": fresh.source.kind, "revision": fresh.revision,
               "count": len(fresh.entries), "structures": fresh.structures,
               "analyses": len(fresh.analyses) if include_analyses else 0}
    if evaluation:
        receipt["evaluation"] = evaluation
    origin = {"type": "job", "collection_kind": "curated", "saved_selection": True,
              **run, "source_run": run, "result_registration": receipt}
    with database.connection() as conn:
        conn.execute("BEGIN IMMEDIATE")
        db = _Writer(database, conn)
        if conn.execute("SELECT 1 FROM molecule_groups WHERE id=?", (group,)).fetchone():
            db._group(conn, group, user, write=True)
            if include_analyses:
                stamp = _now()
                attach(db, conn, fresh, stamp)
                conn.execute("UPDATE molecule_groups SET updated_at=?, origin=json_set(origin,"
                             "'$.result_registration.analyses', (SELECT COUNT(*) FROM molecule_observations "
                             "WHERE group_id=? AND json_extract(context,'$.result_analysis') IS NOT NULL)) "
                             "WHERE id=?", (stamp, group, group))
            return group
        db._create_group(conn, user, name, project_id=fresh.project, import_method="tool_output",
                         origin=origin, group_id=group)
        receptor = {}
        if fresh.receptor:
            from .bound_docking import register_receptor

            receptor = register_receptor(db, user, fresh.receptor, project_id=fresh.project)
            if receptor["target_structure_digest"] != fresh.receptor_digest:
                raise ValueError("The receptor changed. Review the selection again.")
        stamp = _now()
        for entry in fresh.entries:
            key = _id("registered-", _json([group, entry.identity]))
            context = {**run, **receptor, **entry.context, "saved_selection": True, "workstation": socket.gethostname(),
                       "result_revision": digest([fresh.receptor_digest, vars(entry)]),
                       "tool": entry.tool, "result_record": key, "collection_kind": "curated"}
            if entry.candidate:
                context.update(ingest._register_candidate_target(
                    db, user, fresh.project, root, {}, {}, entry.candidate,
                    {**entry.record, "components": entry.components},
                    source_key=key, origin=run))
            prepared = []
            for item in entry.record.get("files", []):
                if item.get("database_structure_policy") == "selected_docking_pose":
                    from .docking_storage import selected_file

                    item, receipt = selected_file(item, entry.context["row"])
                    context.update(receipt)
                    context["structure_digest"] = item["validated_content_sha256"]
                    if receipt and "pose_identity" in context:
                        sha = item["validated_content_sha256"]
                        pose_id = _id("pose-", _json([context["pose_id"], receipt["selected_model"], sha]))
                        identity = dict(context["pose_identity"], id=pose_id, structure_digest=sha)
                        context.update(pose_digest=sha, pose_id=pose_id, pose_identity=identity)
                prepared.append(item)
            molecule = db._put(conn, group, {**entry.record, "files": []}, source_key=key,
                               origin=context, preserve_existing=True, stamp=stamp)
            if molecule != entry.molecule:
                raise ValueError("Molecular identity changed during registration.")
            structures = []
            for item in prepared:
                checksum = item["validated_content_sha256"]
                sid = db.attach_structure(group, molecule, item, context={**context, "structure_digest": checksum},
                                          created_at=stamp)
                structures.append((sid, checksum))
            if structures:
                context["representation_id"], context["structure_digest"] = structures[0]
            if entry.candidate:
                context["candidate"] = entry.candidate
            db.add_observation(group, molecule, entry.tool, root.name, entry.metrics,
                               context={**context, "is_representative": True},
                               source_key=key + ":metrics", created_at=stamp)
        if include_analyses:
            attach(db, conn, fresh, stamp)
    return group
