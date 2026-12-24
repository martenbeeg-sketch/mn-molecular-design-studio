"""Durable metadata replication between trusted workstations.

Each record has a Lamport version; clock skew cannot make an old record win.
Execution records belong to the machine holding the run. Sessions and scientific
files are never replicated. Workshop-managed peers exchange project grants only.
"""
from __future__ import annotations

import json
import fcntl
import logging
from functools import wraps
import sqlite3
import threading
import uuid
from contextlib import contextmanager, nullcontext
from contextvars import ContextVar

from . import config
from .. import workshop_identity
from .. import browser_reviews, browser_shortlist_sync as shortlists, pipeline_template_sync as templates
from .result_history import LABEL_FEATURE, LABEL_KIND, migrate_local_labels, valid_target, validate_label_record
from .store import Store, encoded

_mutex = threading.RLock()
_depth = ContextVar("studio_replication_lock", default=0)
_importing = ContextVar("studio_replication_import", default=False)

IDENTITY_KINDS = {"user", "membership", "project"}
USER_FIELDS = ("id", "username", "display_name", "role", "password_hash", "must_change_password", "disabled", "created_at", "updated_at")
MAX_MOLECULAR_RECORD_BYTES = 8 * 1024 * 1024
MAX_METADATA_PAGE_BYTES = 16 * 1024 * 1024
OPENMM_PROTOCOL_KIND = "openmm_protocol_version"
OPENMM_PROTOCOL_FEATURE = "openmm-protocol-versions.v1"


def metadata_record_limit(kind):
    return MAX_MOLECULAR_RECORD_BYTES if kind in ("molecule_entry", shortlists.KIND) else 2 * 1024 * 1024


def _merge_concurrent_review_values(previous_record, incoming_record):
    """Keep the Lamport winner current while carrying both human edits forward."""
    previous_value = previous_record.get("value") if isinstance(previous_record, dict) else {}
    incoming_value = incoming_record.get("value") if isinstance(incoming_record, dict) else {}
    previous_value = previous_value if isinstance(previous_value, dict) else {}
    incoming_value = incoming_value if isinstance(incoming_value, dict) else {}
    winner = (incoming_record if (incoming_record["counter"], incoming_record["author"])
              > (previous_record["counter"], previous_record["author"]) else previous_record)
    branches = []
    for record, value in ((previous_record, previous_value), (incoming_record, incoming_value)):
        branches.extend(item for item in value.get("_conflicts", []) if isinstance(item, dict))
        branch = {
            "author": str(record.get("author") or ""), "counter": int(record.get("counter") or 0),
            "status": str(value.get("status") or ""), "note": str(value.get("note") or ""),
            "updated_at": str(value.get("updated_at") or ""),
        }
        branches.append(branch)
    unique = {json.dumps(item, sort_keys=True, ensure_ascii=False): item for item in branches}
    merged = dict(winner.get("value") or {})
    merged["_conflicts"] = [unique[key] for key in sorted(unique)]
    return merged


@contextmanager
def locked():
    with _mutex:
        if _depth.get():
            yield
            return
        with (config.home() / "replication.lock").open("a") as handle:
            fcntl.flock(handle, fcntl.LOCK_EX)
            token = _depth.set(1)
            try:
                yield
            finally:
                _depth.reset(token)
                fcntl.flock(handle, fcntl.LOCK_UN)


def identity_edit(function):
    @wraps(function)
    def wrapped(*args, **kwargs):
        if not config.is_peer():
            return function(*args, **kwargs)
        with locked():
            result = function(*args, **kwargs)
            capture_identity()
            return result
    return wrapped


class Replica:
    def __init__(self):
        self.path = config.home() / "replication.sqlite3"
        with self.db() as db:
            db.executescript("""
                PRAGMA journal_mode=WAL;
                CREATE TABLE IF NOT EXISTS records (
                    key TEXT PRIMARY KEY, kind TEXT NOT NULL, author TEXT NOT NULL,
                    counter INTEGER NOT NULL, value TEXT NOT NULL, seq INTEGER NOT NULL);
                CREATE INDEX IF NOT EXISTS records_sequence ON records(seq);
                CREATE INDEX IF NOT EXISTS records_counter ON records(counter);
                CREATE INDEX IF NOT EXISTS openmm_protocol_catalog ON records(key) WHERE kind='openmm_protocol_version';
                CREATE TABLE IF NOT EXISTS state (key TEXT PRIMARY KEY, value TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS conflicts (key TEXT PRIMARY KEY, record TEXT NOT NULL, error TEXT NOT NULL);
            """)
            db.execute("INSERT OR IGNORE INTO state VALUES ('epoch',?)", (str(uuid.uuid4()),))
        self.path.chmod(0o600)

    @contextmanager
    def db(self):
        db = sqlite3.connect(self.path, timeout=20)
        db.row_factory = sqlite3.Row
        try:
            with db:
                yield db
        finally:
            db.close()

    def state(self, key, default=None):
        with self.db() as db:
            row = db.execute("SELECT value FROM state WHERE key=?", (key,)).fetchone()
        return json.loads(row[0]) if row else default

    def set_state(self, key, value):
        with self.db() as db:
            db.execute("INSERT OR REPLACE INTO state VALUES (?,?)", (key, encoded(value)))

    @property
    def epoch(self):
        with self.db() as db:
            return db.execute("SELECT value FROM state WHERE key='epoch'").fetchone()[0]

    def _write(self, db, key, kind, value, *, author=None, counter=None):
        maximum = db.execute("SELECT coalesce(max(counter),0) FROM records").fetchone()[0]
        clock = db.execute("SELECT value FROM state WHERE key='clock'").fetchone()
        maximum = max(maximum, int(clock[0]) if clock else 0)
        seq = db.execute("SELECT coalesce(max(seq),0)+1 FROM records").fetchone()[0]
        author = author or config.identity()
        counter = counter if counter is not None else maximum + 1
        db.execute("INSERT OR REPLACE INTO state VALUES ('clock',?)", (str(max(maximum, counter)),))
        db.execute("INSERT OR REPLACE INTO records VALUES (?,?,?,?,?,?)", (key, kind, author, counter, encoded(value), seq))

    def capture(self, kind, values):
        with self.db() as db:
            existing = {r['key']: r for r in db.execute("SELECT * FROM records WHERE kind=?", (kind,))}
            for key in sorted(set(values) | set(existing)):
                value = values.get(key)
                if key in existing and json.loads(existing[key]['value']) == value:
                    continue
                # A failed import must remain a conflict, not become a local deletion.
                if key not in values and db.execute("SELECT 1 FROM conflicts WHERE key=?", (key,)).fetchone():
                    continue
                self._write(db, key, kind, value)

    def capture_jobs(self):
        own = config.identity()
        import hashlib
        from mn_molecular_design_studio.molecular_database import MolecularDatabase
        with Store().connect() as db:
            rows = db.execute(
                "SELECT j.id,j.local_ref,j.created_at,j.data_state,j.migration_target,s.origin_node,"
                "json_remove(j.payload,'$.request_summary','$.artifacts','$.scientific_lineage') AS payload "
                "FROM jobs j LEFT JOIN submissions s ON s.job_id=j.id "
                "WHERE (j.node_id=? AND j.local_ref IS NOT NULL) "
                "OR (s.origin_node=? AND j.local_ref IS NULL)",
                (own, own),
            ).fetchall()
        source_refs = [f"cluster://{own}/" + row['local_ref'] for row in rows if row['local_ref']]
        legacy_incomplete_refs = set()
        if source_refs:
            marks = ','.join('?' for _ in source_refs)
            with MolecularDatabase().connection() as local_lineage:
                legacy = []
                for stored in local_lineage.execute(
                    f"SELECT ref,snapshot,publication_state,publication_pages FROM scientific_jobs WHERE node_id=? AND ref IN ({marks})", [own, *source_refs]):
                    snapshot = json.loads(stored['snapshot'])
                    if snapshot.get('outputs') is not None:
                        legacy.append(snapshot)
                    elif snapshot.get('publication') and 'source_summary' not in snapshot:
                        # One-time local compaction of pre-correction paged
                        # snapshots. Only migrate if the complete source pages
                        # are present and digest-verified. Never re-publish old
                        # full candidate pages to peers.
                        publication = snapshot['publication']
                        pages = local_lineage.execute(
                            "SELECT page_index,page_sha256,payload FROM scientific_lineage_pages WHERE job_ref=? ORDER BY page_index",
                            (stored['ref'],)).fetchall()
                        expected = publication.get('page_sha256') or []
                        if (stored['publication_state'] == 'complete' and len(pages) == stored['publication_pages']
                                and len(expected) == stored['publication_pages']
                                and all(p['page_index'] == i and p['page_sha256'] == expected[i] for i, p in enumerate(pages))):
                            outputs, dependencies = [], []
                            valid = True
                            for p in pages:
                                page = json.loads(p['payload'])
                                items = page.get('items') or []
                                canonical_items = json.dumps(items, sort_keys=True, separators=(",", ":"), allow_nan=False)
                                if hashlib.sha256(canonical_items.encode()).hexdigest() != p['page_sha256']:
                                    valid = False
                                    break
                                for item in items:
                                    (outputs if item.get('type') == 'output' else dependencies).append(item.get('record') or {})
                            if valid and len(outputs) == publication.get('output_count') and len(dependencies) == publication.get('dependency_count'):
                                snapshot.pop('publication', None)
                                snapshot['outputs'], snapshot['dependencies'] = outputs, dependencies
                                legacy.append(snapshot)
                            else:
                                legacy_incomplete_refs.add(stored['ref'])
                        else:
                            legacy_incomplete_refs.add(stored['ref'])
            if legacy:
                from mn_molecular_design_studio.scientific_lineage import put_snapshot
                for snapshot in legacy:
                    put_snapshot(MolecularDatabase(), snapshot, author=own, rebuild=True)
        current, current_pages = {}, {}
        for row in rows:
            # Mirror the owning catalog's current availability, independent
            # of the last job report, including when missing files reappear.
            value = Store._catalog_payload(row)
            # Keep full requests and file manifests on their owning/coordinator
            # store. Peer mirrors need status and count summaries; sending the
            # artifact path catalog on every heartbeat copied over 100 MB per
            # workstation in this installation.
            value.pop('request_summary', None)
            value.pop('artifacts', None)
            if not row['local_ref']:
                value['submission_origin'] = own
            current['job:' + row['id']] = value
        with self.db() as db, MolecularDatabase().connection() as lineage_db:
            previous = db.execute(
                "SELECT key FROM records WHERE kind='job' AND author=? AND value!='null'",
                (own,),
            ).fetchall()
            for record in previous:
                if record['key'] not in current:
                    self._write(db, record['key'], 'job', None)
            for key, value in current.items():
                value = dict(value)  # Do not accumulate full snapshots in current.
                if value.get('local_reference'):
                    source_ref = 'cluster://' + own + '/' + value['local_reference']
                    snapshot_row = lineage_db.execute("SELECT snapshot FROM scientific_jobs WHERE ref=? AND node_id=?",
                        (source_ref, own)).fetchone()
                    if snapshot_row:
                        snapshot = json.loads(snapshot_row['snapshot'])
                        if source_ref not in legacy_incomplete_refs:
                            value['scientific_lineage'] = dict(snapshot, job=dict(snapshot['job'], cluster_job_id=value['cluster_job_id']))
                        if source_ref not in legacy_incomplete_refs and snapshot.get('publication'):
                            page_rows = lineage_db.execute(
                                "SELECT page_index,payload FROM scientific_lineage_pages WHERE job_ref=? ORDER BY page_index",
                                (snapshot['job']['ref'],),
                            ).fetchall()
                            prefix = 'scientific_lineage_page:' + hashlib.sha256(snapshot['job']['ref'].encode()).hexdigest()
                            for page in page_rows:
                                page_key = prefix + ':' + str(page['page_index']).zfill(8)
                                current_pages[page_key] = json.loads(page['payload'])
                previous = db.execute("SELECT value FROM records WHERE key=?", (key,)).fetchone()
                if not previous or json.loads(previous[0]) != value:
                    self._write(db, key, 'job', value)
            previous_pages = db.execute(
                "SELECT key FROM records WHERE kind='scientific_lineage_page' AND author=? AND value!='null'", (own,)
            ).fetchall()
            for record in previous_pages:
                if record['key'] not in current_pages:
                    self._write(db, record['key'], 'scientific_lineage_page', None)
            for key, value in current_pages.items():
                previous = db.execute("SELECT value FROM records WHERE key=?", (key,)).fetchone()
                if not previous or json.loads(previous[0]) != value:
                    self._write(db, key, 'scientific_lineage_page', value)

    def compact_legacy_job_payloads(self):
        """Remove mirrored file manifests left by versions before peer compaction."""
        with self.db() as db:
            marker = db.execute(
                "SELECT value FROM state WHERE key='legacy_job_payloads_compacted_v1'"
            ).fetchone()
            if marker:
                return 0
            changed = db.execute(
                "UPDATE records SET value=json_remove(value,'$.artifacts','$.request_summary') "
                "WHERE kind='job' AND json_valid(value) "
                "AND (json_type(value,'$.artifacts') IS NOT NULL "
                "OR json_type(value,'$.request_summary') IS NOT NULL)"
            ).rowcount
            db.execute(
                "INSERT OR REPLACE INTO state VALUES ('legacy_job_payloads_compacted_v1',?)",
                (encoded(True),),
            )
            return changed

    def export(self, since=0, limit=500, *, include_molecular=True, include_review_annotations=True, include_entity_names=True,
               include_entity_properties=True, include_openmm_protocols=True, include_result_labels=True,
               include_shortlists=True, include_templates=True):
        if type(since) is not int or since < 0 or type(limit) is not int or not 1 <= limit <= 500:
            raise ValueError("Invalid synchronization cursor.")
        if type(include_molecular) is not bool:
            raise ValueError("Invalid Molecular Database sharing setting.")
        if type(include_shortlists) is not bool:
            raise ValueError("Invalid shortlist sharing setting.")
        if type(include_templates) is not bool:
            raise ValueError("Invalid template sharing setting.")
        if type(include_review_annotations) is not bool:
            raise ValueError("Invalid human review sharing setting.")
        if type(include_entity_names) is not bool:
            raise ValueError("Invalid canonical name sharing setting.")
        if type(include_entity_properties) is not bool:
            raise ValueError("Invalid descriptive property sharing setting.")
        molecular_kinds = ("molecule_group", "molecule_entry", "external_library", "complex_review_annotation", "scientific_lineage_page", "entity_name")
        excluded = set(molecular_kinds) if not include_molecular else set()
        if workshop_identity.enabled():
            excluded.add("user")
        if not include_review_annotations:
            excluded.add("complex_review_annotation")
        if not include_entity_names:
            excluded.add("entity_name")
        if not include_openmm_protocols:
            excluded.add(OPENMM_PROTOCOL_KIND)
        if not include_result_labels:
            excluded.add(LABEL_KIND)
        if not include_templates:
            excluded.add(templates.KIND)
        if not include_molecular or not include_shortlists:
            excluded.update((shortlists.KIND, browser_reviews.KIND))
        with self.db() as db:
            if not excluded and include_entity_properties:
                rows = db.execute("SELECT * FROM records WHERE seq>? ORDER BY seq LIMIT ?", (since, limit)).fetchall()
                cursor = rows[-1]["seq"] if rows else since
            else:
                rows = db.execute(
                    "SELECT * FROM records WHERE seq>? "
                    + ("AND kind NOT IN (" + ",".join("?" for _ in excluded) + ") " if excluded else "")
                    + ("AND (kind!='entity_name' OR json_extract(value,'$.kind') IN ('project','target')) " if not include_entity_properties else "")
                    + "ORDER BY seq LIMIT ?",
                    (since, *sorted(excluded), limit),
                ).fetchall()
                if len(rows) < limit:
                    last_seq = db.execute("SELECT coalesce(max(seq),?) FROM records", (since,)).fetchone()[0]
                    cursor = max(since, int(last_seq))
                else:
                    cursor = rows[-1]["seq"]
        records = []
        page_bytes = 2
        truncated = False
        for row in rows:
            value = json.loads(row['value'])
            if row['kind'] == 'entity_name' and isinstance(value, dict) and not include_entity_properties:
                value.pop('properties', None)
            # Older replicas may still have a pre-compaction job record. Strip
            # its full request and artifact manifests on export too, so it
            # cannot block the peer that first receives it or get re-gossiped
            # to other peers. These paths describe local files and the
            # associated serialized manifests can be hundreds of KB per job.
            if row['kind'] == 'job' and isinstance(value, dict):
                value.pop('request_summary', None)
                value.pop('artifacts', None)
                if not include_molecular:
                    value.pop('scientific_lineage', None)
            record = dict(key=row['key'], kind=row['kind'], author=row['author'], counter=row['counter'], value=value)
            record_bytes = len(encoded(record).encode())
            if record_bytes > metadata_record_limit(row['kind']):
                raise ValueError("A metadata record exceeds its synchronization size limit.")
            if records and page_bytes + record_bytes + 1 > MAX_METADATA_PAGE_BYTES:
                truncated = True
                break
            records.append(record)
            page_bytes += record_bytes + 1
            last_included = row['seq']
        if truncated:
            cursor = last_included
        return {
            'epoch': self.epoch,
            'records': records,
            'cursor': cursor,
            'more': truncated or len(rows) == limit,
        }

    def receive(self, records):
        if not isinstance(records, list) or len(records) > 500:
            raise ValueError("Synchronize at most 500 metadata records per request.")
        if len(encoded(records).encode()) > MAX_METADATA_PAGE_BYTES:
            raise ValueError("The metadata page exceeds its synchronization size limit.")
        known = {n['id'] for n in Store().nodes()} | {config.identity()}
        accepted = 0
        capture_identity()
        # A 500-record page can be mostly molecular-library snapshots. Opening
        # the molecular DB per row re-runs its schema setup hundreds of times
        # during peer catch-up. Reuse one connection for the page, while
        # apply_record still commits or rolls back each row independently.
        has_molecular_entries = any(
            isinstance(record, dict) and record.get('kind') in {'molecule_group', 'molecule_entry', 'complex_review_annotation', 'entity_name'}
            for record in records
        )
        if has_molecular_entries:
            from mn_molecular_design_studio.molecular_database import MolecularDatabase
            molecule_context = MolecularDatabase().connection()
        else:
            molecule_context = nullcontext(None)
        with molecule_context as molecule_connection:
            for record in records:
                if not isinstance(record, dict) or set(record) != {'key','kind','author','counter','value'}:
                    raise ValueError("Invalid peer metadata record.")
                key, kind, author, counter, value = (record[k] for k in ('key','kind','author','counter','value'))
                kinds = IDENTITY_KINDS | {'job', 'scientific_lineage_page', 'molecule_group', 'molecule_entry',
                                          'external_library', 'complex_review_annotation', 'entity_name',
                                          OPENMM_PROTOCOL_KIND, LABEL_KIND, shortlists.KIND, browser_reviews.KIND,
                                          templates.KIND}
                if (author not in known or kind not in kinds or not isinstance(key, str)
                        or not key.startswith(kind + ':') or len(key) > 300
                        or type(counter) is not int or not 0 < counter < 2**62):
                    raise ValueError("Invalid metadata authority or version.")
                if kind == "user" and workshop_identity.enabled():
                    continue  # Ignore legacy peers and never journal their password hashes.
                if len(encoded(record).encode()) > metadata_record_limit(kind):
                    raise ValueError("A metadata record exceeds its synchronization size limit.")
                # Apply each record under the replica lock, then release it before
                # moving to the next. A peer page can contain hundreds of entries;
                # holding the lock for the full page blocked account reads and
                # campaign result collection during a large synchronization catch-up.
                with locked():
                    with self.db() as db:
                        previous = db.execute(
                            "SELECT author,counter,json_extract(value,'$.local_reference') "
                            "AS local_reference,value FROM records WHERE key=?", (key,)
                        ).fetchone()
                        incoming_local_reference = (
                            kind == 'job' and isinstance(value, dict) and value.get('local_reference')
                        )
                        # Most catch-up pages contain already-seen job revisions.
                        # Check the Lamport version before decoding their old JSON;
                        # legacy rows may contain large artifact manifests that
                        # otherwise made an unchanged 50-row page take >15 seconds.
                        promote_candidate = (
                            previous and previous['value'] != 'null'
                            and incoming_local_reference and not previous['local_reference']
                        )
                        old = json.loads(previous['value']) if previous and kind == 'complex_review_annotation' else None
                        incoming_base = value.get('_base_revision') if kind == 'complex_review_annotation' and isinstance(value, dict) else None
                        old_base = old.get('_base_revision') if isinstance(old, dict) else None
                        already_in_review_history = bool(
                            isinstance(value, dict) and isinstance(old, dict)
                            and any(
                                item.get("author") == previous["author"]
                                and item.get("counter") == previous["counter"]
                                for item in value.get("_conflicts", []) if isinstance(item, dict)
                            )
                        )
                        concurrent_review = bool(
                            previous and kind == 'complex_review_annotation' and isinstance(value, dict)
                            and old_base and incoming_base == old_base
                            and not already_in_review_history
                            and {k: v for k, v in value.items() if k != '_base_revision'}
                            != {k: v for k, v in old.items() if k != '_base_revision'}
                        )
                        review_has_conflicts = bool(
                            kind == 'complex_review_annotation' and isinstance(value, dict)
                            and value.get('_conflicts')
                        )
                        if concurrent_review:
                            previous_record = {
                                "key": key, "kind": kind, "author": previous["author"],
                                "counter": previous["counter"], "value": old,
                            }
                            merged = _merge_concurrent_review_values(previous_record, record)
                            try:
                                if (counter, author) > (previous['counter'], previous['author']):
                                    token = _importing.set(True)
                                    try:
                                        self._apply(kind, key, merged, author, molecule_connection=molecule_connection)
                                    finally:
                                        _importing.reset(token)
                                # Publish the merged decision plus both review
                                # branches as a new Lamport version, so the
                                # conflict is visible on every synchronized peer.
                                self._write(db, key, kind, merged, author=config.identity())
                            except (ValueError, PermissionError, sqlite3.IntegrityError) as exc:
                                db.execute("INSERT OR REPLACE INTO conflicts VALUES (?,?,?)", (key, encoded(record), str(exc)))
                                continue
                            losing_record = record if (counter, author) <= (previous['counter'], previous['author']) else previous_record
                            db.execute(
                                "INSERT OR REPLACE INTO conflicts VALUES (?,?,?)",
                                (key, encoded(losing_record), "Concurrent shortlist edits; deterministic Lamport ordering retained both versions for review."),
                            )
                            accepted += 1
                            continue
                        if (previous and not promote_candidate
                                and (counter, author) <= (previous['counter'], previous['author'])):
                            # A failed import may have left a conflict behind
                            # before a newer source revision (often a tombstone)
                            # arrived. Once that newer revision is present, the
                            # stale snapshot is no longer actionable and must
                            # not remain visible or be retried indefinitely.
                            existing_conflict = db.execute("SELECT error FROM conflicts WHERE key=?", (key,)).fetchone()
                            if not existing_conflict or "Concurrent shortlist edits" not in existing_conflict['error']:
                                db.execute("DELETE FROM conflicts WHERE key=?", (key,))
                            continue
                        if previous and kind != 'complex_review_annotation':
                            old = json.loads(previous['value'])
                        if kind == 'job' and value is not None:
                            # A completed purge receipt on this workstation must
                            # win over a stale job record replayed by a peer.
                            with Store().connect() as store_db:
                                purged = store_db.execute(
                                    "SELECT 1 FROM commands WHERE job_id=? AND kind='purge' AND status='completed' "
                                    "AND json_extract(response,'$.status')='purged' LIMIT 1",
                                    (key.split(':', 1)[1],),
                                ).fetchone()
                            if purged:
                                continue
                        # Once accepted, execution-machine ownership outranks origin placeholders.
                        promote = kind == 'job' and value and value.get('local_reference') and not (old or {}).get('local_reference')
                        if kind == 'job' and value is not None and (old or {}).get('local_reference') and not value.get('local_reference'):
                            continue
                        if previous and not promote and (counter, author) <= (previous['counter'], previous['author']):
                            if kind != 'entity_name':
                                db.execute("DELETE FROM conflicts WHERE key=?", (key,))
                            continue
                        try:
                            token = _importing.set(True)
                            try:
                                self._apply(kind, key, value, author, molecule_connection=molecule_connection)
                            finally:
                                _importing.reset(token)
                        except (ValueError, PermissionError, sqlite3.IntegrityError) as exc:
                            db.execute("INSERT OR REPLACE INTO conflicts VALUES (?,?,?)", (key, encoded(record), str(exc)))
                            continue
                        if kind == 'complex_review_annotation' and review_has_conflicts:
                            self._write(db, key, kind, value, author=author, counter=counter)
                            db.execute(
                                "INSERT OR REPLACE INTO conflicts VALUES (?,?,?)",
                                (key, encoded(record), "Concurrent shortlist edits; deterministic Lamport ordering retained both versions for review."),
                            )
                        else:
                            self._write(db, key, kind, value, author=author, counter=counter)
                            db.execute("DELETE FROM conflicts WHERE key=?", (key,))
                        accepted += 1
        return accepted

    def retry_conflicts(self):
        with self.db() as db:
            rows = db.execute("SELECT record FROM conflicts").fetchall()
        for row in rows:
            self.receive([json.loads(row[0])])

    def _apply(self, kind, key, value, author, *, molecule_connection=None):
        identifier = key.split(':', 1)[1]
        if kind == templates.KIND:
            templates.validate(key, value)
            return
        if kind == shortlists.KIND:
            shortlists.validate(key, value)
            return
        if kind == browser_reviews.KIND:
            browser_reviews.validate(key, value)
            return
        if kind == LABEL_KIND:
            validate_label_record(key, value)
            return
        if kind == OPENMM_PROTOCOL_KIND:
            from mn_molecular_design_studio.openmm_protocol_library import validate_replicated_protocol

            validate_replicated_protocol(key, value)
            return
        if kind == 'entity_name':
            from mn_molecular_design_studio.entity_names import apply_record
            from mn_molecular_design_studio.molecular_database import MolecularDatabase
            context = nullcontext(molecule_connection) if molecule_connection is not None else MolecularDatabase().connection()
            with context as connection:
                with connection:
                    apply_record(connection, key, value, author)
            return
        if kind in {'molecule_group', 'molecule_entry', 'external_library', 'complex_review_annotation'}:
            from mn_molecular_design_studio.molecular_database_peer import apply_record
            apply_record(kind, key, value, author, connection=molecule_connection)
            return
        if kind == 'scientific_lineage_page':
            if value is None:
                return
            if not isinstance(value, dict):
                raise ValueError("Invalid scientific lineage page record.")
            import hashlib
            job_ref = str(value.get('job_ref') or '')
            page_index = value.get('page_index')
            expected_key = ('scientific_lineage_page:' + hashlib.sha256(job_ref.encode()).hexdigest() + ':'
                            + str(page_index).zfill(8)) if type(page_index) is int else ''
            if key != expected_key:
                raise PermissionError("Scientific page identity does not match its source-qualified record key.")
            from mn_molecular_design_studio.molecular_database import MolecularDatabase
            from mn_molecular_design_studio.scientific_lineage import put_publication_page
            put_publication_page(MolecularDatabase(), value, author=author)
            return
        if kind == 'job':
            if value is None:
                with Store().connect() as db:
                    previous = db.execute("SELECT node_id,payload,local_ref FROM jobs WHERE id=?", (identifier,)).fetchone()
                    if previous:
                        payload = json.loads(previous['payload'])
                        if previous['node_id'] != author and payload.get('submission_origin') != author:
                            raise PermissionError("Only the job's owning workstation may remove its superseded identity.")
                        db.execute("DELETE FROM jobs WHERE id=?", (identifier,))
                        from mn_molecular_design_studio.molecular_database import MolecularDatabase
                        from mn_molecular_design_studio.scientific_lineage import rebuild_campaigns
                        with MolecularDatabase().connection() as lineage_db:
                            lineage_db.execute("DELETE FROM scientific_jobs WHERE ref=? AND node_id=?",
                                               ('cluster://' + author + '/' + str(previous['local_ref'] or ''), author))
                            rebuild_campaigns(lineage_db)
                return
            if not isinstance(value, dict) or value.get('cluster_job_id') != identifier:
                raise ValueError("Invalid job identity.")
            accepted = bool(value.get('local_reference'))
            if (value.get('node_id') if accepted else value.get('submission_origin')) != author:
                raise PermissionError("Only the job's owning workstation may publish its state.")
            local_ref = value.get('local_reference')
            if accepted:
                parts = str(local_ref).split('/')
                if len(parts) != 2 or any(p in {'', '.', '..'} for p in parts):
                    raise ValueError("Invalid machine-local job reference.")
                fallback_id = config.job_id(author, '/'.join(parts))
                value = dict(value, run_dir=config.artifact_uri(author, *parts))
            # Older runs may have no recorded account/project; preserve the
            # original store's empty ownership fields and admin-only visibility.
            owner_id = str(value.get('owner_id') or '')
            project_id = str(value.get('project_id') or '')
            if value.get('scientific_lineage') is not None:
                from mn_molecular_design_studio.scientific_lineage import validate_snapshot
                validate_snapshot(value['scientific_lineage'], author, value)
            with Store().connect() as db:
                previous = db.execute("SELECT * FROM jobs WHERE id=?", (identifier,)).fetchone()
                if previous and (previous['owner_id'] != owner_id or previous['project_id'] != project_id or accepted and previous['node_id'] not in {None, author}):
                    raise PermissionError("Synchronization cannot change a job's execution machine or user/project ownership.")
                if previous and previous['local_ref'] and not accepted:
                    return
                if accepted:
                    superseded = db.execute("SELECT * FROM jobs WHERE node_id=? AND local_ref=? AND id<>?", (author, '/'.join(parts), identifier)).fetchone()
                    if superseded:
                        if (superseded['id'] != fallback_id or superseded['owner_id'] != owner_id
                                or superseded['project_id'] != project_id):
                            raise PermissionError("Synchronization found a conflicting identity for this workstation run.")
                        db.execute("DELETE FROM jobs WHERE id=?", (superseded['id'],))
                data_state = value.get('data_state', 'present')
                if data_state not in ('present', 'not_found'):
                    raise ValueError("Invalid job data state.")
                target = value.get('migration_target')
                if target is not None and (not accepted or data_state != 'not_found' or not valid_target(target)):
                    raise ValueError("Invalid job migration target.")
                db.execute(
                    "INSERT INTO jobs (id,node_id,local_ref,owner_id,project_id,payload,created_at,data_state,migration_target) "
                    "VALUES (?,?,?,?,?,?,?,?,?) ON CONFLICT(id) DO UPDATE SET "
                    "node_id=excluded.node_id,local_ref=excluded.local_ref,payload=excluded.payload,"
                    "data_state=excluded.data_state,migration_target=excluded.migration_target",
                    (identifier, value.get('node_id'), local_ref, owner_id, project_id,
                     encoded(value), value.get('created_at',''), data_state, target),
                )
            if value.get('scientific_lineage') is not None:
                from mn_molecular_design_studio.molecular_database import MolecularDatabase
                from mn_molecular_design_studio.scientific_lineage import put_manifest, put_snapshot
                if value['scientific_lineage'].get('publication'):
                    put_manifest(MolecularDatabase(), value['scientific_lineage'], author=author, envelope=value)
                else:
                    put_snapshot(MolecularDatabase(), value['scientific_lineage'], author=author, envelope=value)
            return
        from mn_molecular_design_studio import auth, workspace
        if kind == 'project':
            if value is not None and (not isinstance(value, dict) or value.get('id') != identifier or not value.get('name')):
                raise ValueError("Invalid project metadata.")
            org = workspace.load_organization()
            previous = next((project for project in org.get('projects', []) if project.get('id') == identifier), {})
            if previous.get('deleted_at') and (value is None or not value.get('deleted_at')):
                raise ValueError("Deleted project identities cannot be resurrected by peer replay.")
            lifecycle = previous.get('lifecycle') or {}
            if lifecycle.get('status') in {'preparing', 'running', 'attention'} and (
                not isinstance(value, dict) or (value.get('lifecycle') or {}).get('operation_id') != lifecycle.get('operation_id')
            ):
                raise ValueError("Peer metadata cannot clear an active project cleanup lock.")
            projects = [p for p in org.get('projects',[]) if p.get('id') != identifier]
            if value is not None:
                projects.append(value)
            workspace.save_organization(dict(org, projects=projects))
            return
        if workshop_identity.enabled():
            if kind == "user":
                return
            if kind == "membership" and value is not None:
                workshop_identity.refresh(auth._database_path())
        with auth._connection() as db:
            if kind == 'user':
                if value is None:
                    db.execute('DELETE FROM users WHERE id=?', (identifier,))
                    return
                if not isinstance(value, dict) or set(value) != set(USER_FIELDS) or value['id'] != identifier or value['role'] not in {'admin','user'} or not str(value['password_hash']).startswith('scrypt$'):
                    raise ValueError("Invalid synchronized account.")
                auth._normalize_username(value['username'])
                previous = db.execute('SELECT password_hash,disabled FROM users WHERE id=?', (identifier,)).fetchone()
                if previous and (previous['password_hash'] != value['password_hash'] or value['disabled']):
                    db.execute('DELETE FROM sessions WHERE user_id=?', (identifier,))
                columns = ','.join(USER_FIELDS)
                updates = ','.join(k+'=excluded.'+k for k in USER_FIELDS if k != 'id')
                db.execute('INSERT INTO users ('+columns+') VALUES ('+','.join('?' for _ in USER_FIELDS)+') ON CONFLICT(id) DO UPDATE SET '+updates, tuple(value[k] for k in USER_FIELDS))
            else:
                parts = identifier.split(':')
                if len(parts) != 2:
                    raise ValueError("Invalid project membership.")
                if value is None:
                    db.execute('DELETE FROM project_memberships WHERE project_id=? AND user_id=?', parts)
                elif value.get('project_id') != parts[0] or value.get('user_id') != parts[1]:
                    raise ValueError("Membership identity cannot change.")
                else:
                    db.execute('INSERT OR REPLACE INTO project_memberships VALUES (?,?,?,?)', tuple(value[k] for k in ('project_id','user_id','granted_by','granted_at')))


def _changed_peer_jobs(jobs, published):
    """Return only catalog rows whose compact status projection changed."""
    changed = []
    for row in jobs:
        if not isinstance(row, dict):
            continue
        reference = str(row.get('task_group') or '') + '/' + str(row.get('run_id') or '')
        signature = tuple(row.get('_signature') or ())
        if reference != '/' and published.get(reference) != signature:
            compact = dict(row)
            # Store.heartbeat merges sparse rows over older payloads. Empty
            # these two local-only fields explicitly so an earlier mirrored
            # manifest/input cannot remain in the peer catalog indefinitely.
            compact['artifacts'] = []
            compact['request_summary'] = {}
            changed.append(compact)
    return changed


def capture_identity():
    if not config.is_peer() or _importing.get():
        return
    from mn_molecular_design_studio import auth, workspace
    with locked():
        db = auth._connect()
        try:
            users = None if workshop_identity.enabled() else {
                "user:"+r['id']: dict(r) for r in db.execute('SELECT * FROM users')}
            members = {"membership:"+r['project_id']+':'+r['user_id']: dict(r) for r in db.execute('SELECT * FROM project_memberships')}
        finally:
            db.close()
        projects = {'project:'+p['id']: p for p in workspace.load_organization().get('projects',[])}
        replica = Replica()
        for kind, values in (('user',users), ('project',projects), ('membership',members)):
            if values is not None:
                replica.capture(kind, values)


def sync_peer(peer, snapshot, jobs=None):
    from . import transport
    from mn_molecular_design_studio.molecular_database_peer import flush_member_removals
    flush_member_removals(peer)
    replica = Replica()
    migrate_local_labels(replica)
    templates.migrate_local(replica)
    share_molecular_database = config.load().get("share_molecular_database", True)
    if share_molecular_database:
        from mn_molecular_design_studio.molecular_database_peer import capture
        capture(replica)
        shortlists.migrate_local_lists(replica)
        from mn_molecular_design_studio.entity_names import publish
        publish()
    state = replica.state('peer:'+peer['id'], {'push':0, 'pull':0})
    job_rows = jobs if isinstance(jobs, list) else []
    responses = []
    for offset in range(0, max(1, len(job_rows)), 1000):
        response = transport.node_request('/peer/hello', {
            'node_id': config.identity(), 'snapshot': snapshot,
            'check_templates': not state.get(templates.FEATURE) and templates.enabled(),
            'reference_probes': Store().reference_probes(),
            'jobs': job_rows[offset:offset + 1000],
        }, method='POST', base_url=peer['url'], timeout=45)
        if response.get('node_id') != peer['id']:
            raise ValueError("The peer API belongs to a different workstation. Check its SSH tunnel.")
        responses.append(response)
        if job_rows[offset:offset + 1000]:
            Store().pulse(peer['id'], response['snapshot'])
    response = responses[-1]
    if not job_rows:
        Store().pulse(peer['id'], response['snapshot'])
    if state.get('epoch') != response['epoch']:
        state = {'push':0, 'pull':0, 'epoch':response['epoch']}
    # Keep the full-sharing cursor parked while sharing is disabled. The
    # filtered cursor skips old library metadata without losing the ability to
    # resume full replication if an administrator enables it later.
    supports_review_annotations = "complex-review-annotation.v1" in response.get("replication_features", [])
    if share_molecular_database and not supports_review_annotations:
        cursor_name, pull_cursor_name = "push_without_review_annotations", "pull_without_review_annotations"
    else:
        cursor_name = "push" if share_molecular_database else "push_without_molecular"
        pull_cursor_name = "pull" if share_molecular_database else "pull_without_molecular"
    if not share_molecular_database:
        state.setdefault(cursor_name, state.get("push", 0))
        state.setdefault(pull_cursor_name, state.get("pull", 0))
    elif not supports_review_annotations:
        state.setdefault(cursor_name, 0)
        state.setdefault(pull_cursor_name, 0)
    supports_entity_names = "entity-names.v1" in response.get("replication_features", [])
    if share_molecular_database and supports_entity_names:
        cursor_name += "_entity_names_v1"
        pull_cursor_name += "_entity_names_v1"
        state.setdefault(cursor_name, 0)
        state.setdefault(pull_cursor_name, 0)
    supports_entity_properties = supports_entity_names and "entity-properties.v1" in response.get("replication_features", [])
    if share_molecular_database and supports_entity_properties:
        cursor_name += "_properties_v1"
        pull_cursor_name += "_properties_v1"
        state.setdefault(cursor_name, 0)
        state.setdefault(pull_cursor_name, 0)
    supports_openmm_protocols = OPENMM_PROTOCOL_FEATURE in response.get("replication_features", [])
    supports_result_labels = LABEL_FEATURE in response.get("replication_features", [])
    supports_shortlists = share_molecular_database and shortlists.FEATURE in response.get("replication_features", [])
    supports_templates = templates.enabled() and templates.FEATURE in response.get("replication_features", [])
    if supports_templates and "first_template_seq" in response:
        # A previous release may have advanced its pull cursor past records it
        # couldn't request. Catch up without replaying the entire lab history.
        first = response["first_template_seq"]
        if type(first) is int and first > 0:
            for name in state:
                if name.startswith("pull") and type(state[name]) is int:
                    state[name] = min(state[name], first - 1)
        state[templates.FEATURE] = True
    # Keep unfiltered cursors parked for peers that haven't upgraded yet.
    # Otherwise a skipped edit or clear could be lost when support arrives.
    for supported, suffix in ((supports_openmm_protocols, "_without_openmm_protocols"),
                              (supports_result_labels, "_without_result_labels"),
                              (supports_shortlists, "_without_shortlists"),
                              (supports_templates, "_without_templates")):
        if not supported:
            state.setdefault(cursor_name + suffix, state[cursor_name])
            state.setdefault(pull_cursor_name + suffix, state[pull_cursor_name])
            cursor_name += suffix
            pull_cursor_name += suffix
    # Independent durable cursors let a machine catch up after any length of outage.
    # A 500-row first-contact page can contain enough new job records to keep
    # the receiver in SQLite/index-trigger work past the HTTP timeout. Small
    # pages bound each request and let heartbeats make progress between peers.
    replication_page_size = 50
    for _ in range(20):
        page = replica.export(
            state[cursor_name], limit=replication_page_size,
            include_molecular=share_molecular_database,
            include_review_annotations=supports_review_annotations,
            include_entity_names=supports_entity_names,
            include_entity_properties=supports_entity_properties,
            include_openmm_protocols=supports_openmm_protocols,
            include_result_labels=supports_result_labels,
            include_shortlists=supports_shortlists,
            include_templates=supports_templates,
        )
        if page['records']:
            transport.node_request('/peer/records', {'records':page['records']}, method='POST', base_url=peer['url'], timeout=15)
        state[cursor_name] = page['cursor']
        replica.set_state('peer:'+peer['id'],state)
        if not page['more']:
            break
    for _ in range(20):
        page = transport.node_request(
            '/peer/records?since='+str(state[pull_cursor_name])
            + ("&include_molecular=true" if share_molecular_database else "&include_molecular=false")
            + ("&include_review_annotations=true" if supports_review_annotations else "")
            + ("&include_entity_names=true" if supports_entity_names else "")
            + ("&include_entity_properties=true" if supports_entity_properties else "")
            + ("&include_openmm_protocols=true" if supports_openmm_protocols else "")
            + ("&include_result_labels=true" if supports_result_labels else "")
            + ("&include_shortlists=true" if supports_shortlists else "")
            + ("&include_templates=true" if supports_templates else "")
            + f"&limit={replication_page_size}",
            base_url=peer['url'], timeout=15,
        )
        replica.receive(page['records'])
        state[pull_cursor_name] = page['cursor']
        replica.set_state('peer:'+peer['id'],state)
        if not page['more']:
            break
    replica.retry_conflicts()
    from mn_molecular_design_studio import analysis_sync, import_history_sync, screening_sync
    if share_molecular_database and import_history_sync.FEATURE in response.get("replication_features", []):
        try:
            import_history_sync.sync_peer(peer)
        except Exception:
            logging.getLogger(__name__).exception("Dataset import history sync failed for %s", peer.get("id"))
    if share_molecular_database and screening_sync.FEATURE in response.get("replication_features", []):
        try:
            screening_sync.sync_peer(peer)
        except Exception:
            logging.getLogger(__name__).exception("Screening sync failed for %s; will retry", peer.get("id"))
    if share_molecular_database and analysis_sync.FEATURE in response.get("replication_features", []):
        try:
            analysis_sync.sync_peer(peer)
        except Exception:
            logging.getLogger(__name__).exception("Analysis file sync failed for %s; will retry", peer.get("id"))
    try:
        from mn_molecular_design_studio.molecular_database_peer import materialize_portable_structures
        materialize_portable_structures(peer=peer)
    except Exception:
        logging.getLogger(__name__).exception("Could not materialize portable molecular Database structures from %s", peer.get("id"))
    return response.get('reference_probes',[])
