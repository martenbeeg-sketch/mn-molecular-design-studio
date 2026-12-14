"""Portable candidate inputs and verified result collection over trusted peer commands.

Uses the existing submission database, leases, blobs, authorization and artifact
commands. Never reads a remote absolute pathname on the originating machine.
"""
from __future__ import annotations

import copy
import hashlib
import json
import re
import time
import zipfile
from pathlib import Path
from urllib.parse import urlsplit

from . import bundles, capabilities, config
from .store import Store


def actor(owner_id, project_id, *, allow_development=False):
    from mn_molecular_design_studio import auth
    user = next((u for u in auth.list_users() if u['id'] == owner_id and not u.get('disabled')), None)
    # API-created development-user jobs can run later under the scheduler's
    # environment, which may not inherit the API's development-mode setting.
    if user is None and allow_development and owner_id == auth.development_user()['id']:
        user = auth.development_user()
    if user is None:
        raise PermissionError('The candidate pipeline account is unavailable.')
    auth.require_project_access(user, project_id)
    from .service import user_record
    return user_record(user)


class NoEligiblePeerAvailable(ValueError):
    """No currently available distinct peer; a scheduler queue may still accept work."""


def select_eligible_peer(
    needs, *, origin_node, ordinal=1, exclude_node_ids=(), include_origin_node=False, owner_id=None,
):
    """Choose a currently-capable workstation using its live resource capacity.

    ``include_origin_node`` is used by distributed campaign batches: the
    campaign's coordinator may also have eligible GPUs. Other callers retain
    the historical peer-only behavior by default.
    """
    store = Store()
    excluded = {str(value) for value in exclude_node_ids if value}
    def peer_options(requirements):
        return [
            item for item in store.placement_options(requirements, origin_node=origin_node, owner_id=owner_id)
            if (include_origin_node or item.get("node_id") != origin_node)
            and item.get("node_id") not in excluded
        ]

    options = peer_options(needs)
    reference_probe_pending = False
    if not options and (needs.get("references") or needs.get("reference_hashes")):
        # A pinned submission with its full requirements remains queued until
        # the agent publishes exact hashes. Use the probe-only requirements to
        # choose a reachable, otherwise-capable peer; the scheduler still
        # applies the original requirements before any worker can claim it.
        probe_needs = {**needs, "references": [], "reference_hashes": {}}
        options = peer_options(probe_needs)
        reference_probe_pending = bool(options)
    if not options:
        raise NoEligiblePeerAvailable(
            "No distinct compatible peer workstation is currently available for eligible execution."
        )
    index = (max(1, int(ordinal)) - 1) % len(options)
    return {
        "node_id": str(options[index]["node_id"]),
        "reference_probe_pending": reference_probe_pending,
    }


def pack_request(request, destination):
    """Stage selected input files, recursively rebasing candidate JSONL contents.

    References/checkpoints stay on workers. A source directory is represented
    by just the candidate snapshot, rather than copying a run or its database.
    """
    from mn_molecular_design_studio.runtime import reference_root
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import (
        ARTIFACT_PROVENANCE_KEYS, is_operational_path_key, resolve_stored_path,
    )
    reference = reference_root().resolve()
    files, source_paths, checksums, refs = {}, {}, {}, set()
    total = 0
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)

    def stage(path, base):
        nonlocal total
        path = path.resolve(strict=True)
        if path in source_paths:
            return source_paths[path]
        if not path.is_file():
            raise ValueError('Candidate transfer requires files, not arbitrary directories.')
        relative = f'inputs/{len(source_paths):05d}/{path.name}'
        source_paths[path] = relative
        if path.suffix == '.jsonl':
            content = ''.join(json.dumps(transform(json.loads(line), path.parent)) + '\n'
                              for line in path.read_text().splitlines() if line.strip()).encode()
        else:
            if path.stat().st_size > bundles.MAX_BYTES:
                raise ValueError('Candidate input file exceeds the 512 MB transfer limit.')
            content = path.read_bytes()
        total += len(content)
        if total > bundles.MAX_BYTES:
            raise ValueError('Candidate input bundle exceeds the 512 MB transfer limit; reduce batch size.')
        files[relative] = content
        checksums[relative] = hashlib.sha256(content).hexdigest()
        return relative

    def transform(value, base, key=''):
        if key in ARTIFACT_PROVENANCE_KEYS:
            return copy.deepcopy(value)
        if isinstance(value, dict):
            # Measurements are historical data, including native checkpoint labels;
            # they are not operational paths for the downstream worker.
            if key in {'metrics', 'native_measurements', 'handler_metrics', 'source_provenance'}:
                return copy.deepcopy(value)
            # Upstream execution/checkpoint records describe history, not
            # files required by this new task. Preserve them as opaque origin
            # records rather than installing upstream models or transferring
            # recursively referenced prior candidate collections.
            provenance = {'candidate_execution', 'checkpoint_provenance', 'input_provenance'} if key == 'raw_metadata' else set()
            source_run = value.get('source_run_dir')
            owned_source = isinstance(source_run, str) and source_run.startswith('cluster://')
            candidates = value.get('candidates_jsonl')
            if owned_source and candidates and candidates != source_run.rstrip('/') + '/artifacts/normalized_candidates/candidates.jsonl':
                raise ValueError('Select the normalized candidate manifest from the owning source run.')
            skipped = {'source_run_dir', 'candidates_jsonl'} if owned_source else {'source_run_dir'}
            # A saved prediction's contract describes its upstream input.
            # Contracts on new prediction tasks still stage source_structure.
            saved_contract = key == 'raw_metadata' and 'scientific_contract' in value
            if saved_contract:
                skipped.add('scientific_contract')
            saved_settings = key == 'raw_metadata' and 'effective_settings' in value
            if saved_settings:
                skipped.add('effective_settings')
            result = {k: ({'origin_node': config.identity(), 'record': json.dumps(v, sort_keys=True)}
                          if k in provenance else transform(v, base, k))
                      for k, v in value.items() if k not in skipped}
            if saved_contract:
                result['scientific_contract'] = copy.deepcopy(value['scientific_contract'])
            if saved_settings:
                # These are upstream engine settings, including container-local checkpoints.
                result['effective_settings'] = copy.deepcopy(value['effective_settings'])
            if owned_source:
                # The coordinator checks source project access and pins the
                # request to the workstation that owns these paths.
                result['source_run_dir'] = source_run
                if 'candidates_jsonl' in value:
                    result['candidates_jsonl'] = candidates
            elif source_run and candidates:
                uri = result['candidates_jsonl']
                if not uri.startswith('cluster-input:///'):
                    raise ValueError('A portable candidate snapshot is required.')
                result['source_run_dir'] = uri.rsplit('/', 1)[0]
            return result
        if isinstance(value, list):
            return [transform(v, base, key) for v in value]
        if not isinstance(value, str) or not value:
            return value
        try:
            path = resolve_stored_path(value, run_dir=base, must_exist=True)
        except (OSError, ValueError):
            path = None
        if path is not None and path.is_file():
            path = path.resolve()
            if path.is_relative_to(reference) and path.suffix not in {'.pdb', '.cif', '.mmcif', '.a3m', '.fasta', '.fa'}:
                relative = path.relative_to(reference).as_posix(); refs.add(relative)
                return 'reference:///' + relative
            return 'cluster-input:///' + stage(path, base)
        if is_operational_path_key(key) and value.startswith('/'):
            raise ValueError(f'Worker-specific path cannot be transferred: {key}')
        return value

    prepared = transform(copy.deepcopy(request), destination.parent)
    with zipfile.ZipFile(destination, 'w', compression=zipfile.ZIP_DEFLATED) as archive:
        for relative, content in sorted(files.items()):
            archive.writestr(zipfile.ZipInfo(relative, date_time=(1980, 1, 1, 0, 0, 0)), content)
        archive.writestr(zipfile.ZipInfo('input-manifest.json', date_time=(1980, 1, 1, 0, 0, 0)), json.dumps({'schema_version': 1, 'sha256': checksums}, sort_keys=True))
    checksum = bundles.digest_file(destination)
    blob = bundles.blob_path(checksum)
    if not blob.exists():
        blob.write_bytes(destination.read_bytes()); blob.chmod(0o600)
    return prepared, checksum, sorted(refs), total


def submit(request, manifest, submission_key, settings, *, owner_id, project_id, state, persist=None,
           allow_development=False):
    if config.load()['mode'] not in {'peer', 'coordinator'}:
        raise ValueError('Candidate peer dispatch requires an enrolled peer or coordinator origin.')
    user = actor(owner_id, project_id, allow_development=allow_development)
    if 'prepared_envelope' not in state:
        prepared, checksum, references, size = pack_request(request, Path(manifest).with_suffix('.inputs.zip'))
        needs = capabilities.requirements(request, references=references)
        from .gpu_runtime import profiles, request_images
        needs['gpu_runtime_profiles'] = profiles(request_images(request))
        requested_placement = str(settings.get('placement') or 'auto')
        placement = requested_placement
        if settings.get('workstation_pool'):
            needs['allowed_workstations'] = settings['workstation_pool']
        if settings.get('batch_step_group'):
            needs['batch_step_group'] = settings['batch_step_group']
        if requested_placement == 'eligible':
            selection = select_eligible_peer(
                needs,
                origin_node=config.identity(), owner_id=owner_id,
                ordinal=settings.get('placement_ordinal', 1),
                exclude_node_ids=settings.get('exclude_node_ids', ()),
                include_origin_node=bool(settings.get('include_origin_node', False)),
            )
            state['placement_policy'] = 'eligible'
            state['placement_node_id'] = selection['node_id']
            state['placement_reference_probe_pending'] = selection['reference_probe_pending']
            placement = selection['node_id']
        state['prepared_envelope'] = dict(kind='workflow', payload=prepared, bundle_id=checksum,
            project_id=project_id, requirements=needs, origin_node=config.identity(),
            placement=placement, idempotency_key=submission_key)
        state['input_transfer_bytes'] = size
        # Persist the immutable bundle and idempotency key before asking the
        # coordinator to accept the job. A controller restart after acceptance
        # can safely repeat the request and recover the same cluster job.
        if persist is not None:
            persist()
    envelope = state['prepared_envelope']
    with Store().connect() as db:
        db.execute('CREATE TABLE IF NOT EXISTS blob_grants(digest TEXT,owner_id TEXT,PRIMARY KEY(digest,owner_id))')
        db.execute('INSERT OR IGNORE INTO blob_grants VALUES (?,?)', (envelope['bundle_id'], owner_id))
    from .service import accept_submission
    result = accept_submission(envelope, user)['job']
    state['cluster_job_id'] = result['cluster_job_id']
    if persist is not None:
        persist()
    return result


def recover_submission(submission_key, *, owner_id, project_id, allow_development=False):
    """Read an existing idempotent submission without creating or dispatching work."""
    user = actor(owner_id, project_id, allow_development=allow_development)
    store = Store()
    with store.connect() as db:
        row = db.execute("SELECT job_id FROM submissions WHERE owner_id=? AND idempotency_key=?",
                         (user['id'], submission_key)).fetchone()
    return store.job(row['job_id'], user) if row else None


def _artifact(state, job_id, relative, user, directory, *, persist_transfers=None):
    """Resume one authenticated artifact command and verify its returned blob."""
    store = Store()
    transfers = state.setdefault('transfers', {})
    transfer = transfers.setdefault(relative, {})
    if 'command_id' not in transfer:
        transfer.update(store.action(job_id, 'artifact', {'path': relative}, user))
        if persist_transfers is not None:
            persist_transfers(transfers)
        return None
    command = store.command(transfer['command_id'], user)
    if command['status'] == 'failed':
        raise ValueError('Remote artifact transfer failed: ' + str(command.get('error')))
    if command['status'] != 'completed':
        return None
    checksum = command['response'].get('blob_id')
    blob = bundles.blob_path(checksum)
    if not blob.is_file():
        # Existing peer artifact commands upload blobs to their originating
        # store. An expired copy can be requested again without rerunning inference.
        transfer.pop('command_id', None)
        if persist_transfers is not None:
            persist_transfers(transfers)
        return None
    if bundles.digest_file(blob) != checksum:
        raise ValueError('Remote output failed its SHA-256 integrity check.')
    relative_path = Path(relative)
    directory = Path(directory).resolve()
    path = (directory / relative_path).resolve()
    if relative_path.is_absolute() or not path.is_relative_to(directory):
        raise ValueError('Remote artifact path escapes the candidate collection.')
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.is_file() or bundles.digest_file(path) != checksum:
        temporary = path.with_suffix(path.suffix + '.transfer')
        temporary.write_bytes(blob.read_bytes()); temporary.replace(path)
    transfer.update(sha256=checksum, bytes=path.stat().st_size)
    if persist_transfers is not None:
        persist_transfers(transfers)
    return path


def poll_summary(batch, *, owner_id, project_id, allow_development=False):
    """Poll remote execution without requesting or copying any result artifacts.

    The worker publishes a bounded identity/count summary in its ordinary job
    heartbeat. Full normalized rows and structures remain at the source run.
    """
    user = actor(owner_id, project_id, allow_development=allow_development)
    job = Store().job(batch["cluster_job_id"], user)
    batch["worker"] = job.get("node_id")
    batch["wait_reason"] = job.get("wait_reason") or ""
    status = str(job.get("status") or "queued").casefold()
    if status in {"succeeded"}:
        status = "completed"
    if status == "completed":
        summary = job.get("candidate_summary")
        if not isinstance(summary, dict) or summary.get("status") != "complete":
            metrics = job.get("metrics") if isinstance(job.get("metrics"), dict) else {}
            count = metrics.get("candidate_count")
            if type(count) is not int or count < 0:
                return "summary_unavailable", job
            summary = {
                "schema_version": 1, "status": "complete", "candidate_count": count,
                "eligible_count": count,
                "native_filter_counts": {"passed": 0, "failed": 0, "unavailable": count},
                "acceptance_counts": {"accepted": 0, "rejected": 0, "unresolved": 0, "not_evaluated": count},
                "summary_source": "completed_job_metrics",
            }
        count = summary.get("candidate_count")
        eligible_count = summary.get("eligible_count")
        native_counts = summary.get("native_filter_counts")
        acceptance_counts = summary.get("acceptance_counts")
        native_vs_acceptance = summary.get("native_filter_vs_acceptance")
        if (type(count) is not int or count < 0 or type(eligible_count) is not int or not 0 <= eligible_count <= count
                or not isinstance(native_counts, dict)
                or not isinstance(acceptance_counts, dict)
                or sum(int(native_counts.get(key, -1)) for key in ("passed", "failed", "unavailable")) != eligible_count
                or any(type(native_counts.get(key)) is not int or native_counts[key] < 0
                       for key in ("passed", "failed", "unavailable"))
                or any(type(acceptance_counts.get(key)) is not int or acceptance_counts[key] < 0
                       for key in ("accepted", "rejected", "unresolved", "not_evaluated"))
                or sum(acceptance_counts[key] for key in ("accepted", "rejected", "unresolved", "not_evaluated")) != count):
            return "summary_unavailable", job
        structure_count = summary.get("structure_count")
        complex_count = summary.get("complex_count")
        target_systems = summary.get("target_systems")
        if (structure_count is not None and (type(structure_count) is not int or not 0 <= structure_count <= count)
                or complex_count is not None and (type(complex_count) is not int or complex_count < 0
                                                  or (structure_count is not None and complex_count > structure_count))):
            return "summary_unavailable", job
        if target_systems is not None:
            if (not isinstance(target_systems, list) or len(target_systems) > count
                    or any(not isinstance(target, dict)
                           or not isinstance(target.get("identity"), str)
                           or not re.fullmatch(r"sequence:[0-9a-f]{64}", target["identity"])
                           or type(target.get("sequence_length")) is not int
                           or target["sequence_length"] < 1
                           or not isinstance(target.get("label"), str)
                           or len(target["label"]) > 160
                           or ("reference_type" in target and target["reference_type"] not in
                               {"sequence_only", "structure_backed", "unknown"})
                           or {"sequence", "target_sequence", "candidate_id"}.intersection(target)
                           for target in target_systems)):
                return "summary_unavailable", job
        target_reference_type = summary.get("target_reference_type")
        if target_reference_type is not None and target_reference_type not in {
                "sequence_only", "structure_backed", "unknown"}:
            return "summary_unavailable", job
        if native_vs_acceptance is not None:
            expected_acceptance = {"accepted", "rejected", "unresolved", "not_evaluated"}
            expected_native = {"passed", "failed", "unavailable"}
            if (not isinstance(native_vs_acceptance, dict)
                    or set(native_vs_acceptance) != expected_native
                    or any(not isinstance(native_vs_acceptance.get(key), dict)
                           or set(native_vs_acceptance[key]) != expected_acceptance
                           or any(type(value) is not int or value < 0
                                  for value in native_vs_acceptance[key].values())
                           for key in expected_native)
                    or any(sum(native_vs_acceptance[key].values()) != native_counts.get(key)
                           for key in expected_native)
                    or any(sum(native_vs_acceptance[native].get(key, 0) for native in expected_native)
                           > acceptance_counts.get(key, 0) for key in expected_acceptance)):
                return "summary_unavailable", job
        if summary.get("acceptance_evaluation") == "worker_local_saved_evidence":
            # Completion heartbeats carry aggregate counts only. Candidate
            # identities and structures remain on the producer until final
            # accepted-output collection.
            forbidden = {
                "candidates", "candidate_records", "accepted_candidate_ids",
                "accepted_sequence_hashes", "candidate_sequences",
            }
            if forbidden.intersection(summary):
                return "summary_unavailable", job
        batch["candidate_summary"] = copy.deepcopy(summary)
        return "completed", job
    if status in {"failed", "cancelled", "lost"}:
        return status, job
    node = next((n for n in Store().nodes() if n["id"] == job.get("node_id")), None)
    if node and node["availability"] != "online":
        batch["wait_reason"] = "Execution workstation disconnected; retaining its job identity until reconciliation."
        return "disconnected", job
    return status, job


def poll(batch, *, owner_id, project_id, allow_development=False, persist_transfers=None,
         candidate_collection="artifacts/normalized_candidates/candidates.jsonl", require_result=True,
         retain_worker_artifacts=False):
    """Collect verified candidate files, or just the result receipt for an ensemble."""
    collection_path = Path(candidate_collection) if candidate_collection is not None else None
    if collection_path is not None and (collection_path.is_absolute() or ".." in collection_path.parts
            or not str(collection_path).startswith("artifacts/") or collection_path.suffix != ".jsonl"):
        raise ValueError("Candidate collection must be a safe run-relative JSONL artifact path.")
    if collection_path is None and not require_result:
        raise ValueError("Collecting a job without a candidate collection requires its result receipt.")
    user = actor(owner_id, project_id, allow_development=allow_development)
    store = Store()
    job = store.job(batch['cluster_job_id'], user)
    batch['worker'] = job.get('node_id')
    batch['wait_reason'] = job.get('wait_reason') or ''
    status = job.get('status', 'queued')
    collection = collection_path.as_posix() if collection_path is not None else None
    remote_root = str(job.get('location') or '').rstrip('/')
    catalog = {str(a.get('relative_path') or a.get('path') or '').removeprefix(remote_root + '/') for a in job.get('artifacts', [])}
    partial = status in {'failed', 'cancelled', 'lost'} and collection in catalog
    if status in {'failed', 'cancelled', 'lost'}:
        if not partial:
            # Native files may exist before normalization. Keep that execution
            # identity for forensic recovery instead of duplicating completed work.
            if any(p.startswith('artifacts/raw/') for p in catalog):
                batch['quarantined'] = True
            return status, None, job
    if status != 'completed' and not partial:
        node = next((n for n in store.nodes() if n['id'] == job.get('node_id')), None)
        if node and node['availability'] != 'online':
            batch['wait_reason'] = 'Execution workstation disconnected; retaining its job identity until reconciliation.'
            return 'disconnected', None, job
        return status, None, job
    directory = Path(batch['manifest']).with_suffix('.collected')
    names = ['metadata.json', 'input.json', collection] if collection else ['metadata.json']
    if require_result and (not partial or 'result.json' in catalog):
        names.append('result.json')
    paths = {
        name: _artifact(
            batch, batch['cluster_job_id'], name, user, directory,
            persist_transfers=persist_transfers,
        )
        for name in names
    }
    if not all(paths.values()):
        return 'collecting', None, job
    metadata = json.loads(paths['metadata.json'].read_text())
    result = json.loads(paths['result.json'].read_text()) if 'result.json' in paths else {}
    if not partial and metadata.get('status') != 'completed':
        raise ValueError('Remote job completion disagrees with its scientific artifacts.')
    if not partial and require_result and result.get('success') is not True:
        raise ValueError('Remote job completion disagrees with its scientific artifacts.')
    if collection is None:
        return "completed", {
            "result": result, "result_path": paths["result.json"], "artifact_paths": catalog,
        }, job | {"metadata": metadata}
    rows = [json.loads(line) for line in paths[collection].read_text().splitlines() if line.strip()]
    receipt = None
    if 'native_execution.json' in catalog:
        receipt_path = _artifact(
            batch, batch['cluster_job_id'], 'native_execution.json', user, directory,
            persist_transfers=persist_transfers,
        )
        if receipt_path is None:
            return 'collecting', None, job
        receipt = json.loads(receipt_path.read_text())
    missing = set()
    remote_root = str(job.get('location') or '').rstrip('/')
    # Portable paths belong to the execution worker; resolve only run-relative
    # files from its artifact catalog. Never interpret foreign absolute paths here.
    artifacts = {str(a.get('relative_path') or a.get('path') or '').removeprefix(remote_root + '/') for a in job.get('artifacts', [])}
    parameters = ((batch.get('prepared_envelope') or {}).get('payload') or {}).get('parameters') or {}
    source_uri = parameters.get('source_run_dir') if isinstance(parameters, dict) else None
    source = urlsplit(str(source_uri or ''))
    source_ref = source.path.strip('/')
    source_prefix = source_ref + '/' if source.scheme == 'cluster' and source.netloc == job.get('node_id') else None

    def source_artifact(reference):
        state = batch.setdefault('source_artifacts', {})
        if not state.get('job_id'):
            with store.connect() as db:
                record = db.execute('SELECT id FROM jobs WHERE node_id=? AND local_ref=?',
                                    (source.netloc, source_ref)).fetchone()
            if not record or store.job(record['id'], user).get('project_id') != project_id:
                raise ValueError('The saved source artifact must belong to this project.')
            state['job_id'] = record['id']
        relative = reference[len(source_prefix):]
        path = _artifact(state, state['job_id'], relative, user, directory / 'source',
                         persist_transfers=persist_transfers)
        if path is None:
            missing.add(reference)
        return str(path) if path is not None else 'cluster://' + source.netloc + '/' + reference

    def rewrite(value, key='', parent_key=''):
        if isinstance(value, dict):
            return {k: rewrite(v, k, key) for k, v in value.items()}
        if isinstance(value, list):
            return [rewrite(v, key, parent_key) for v in value]
        if not isinstance(value, str):
            return value
        relative = None
        pae_source = parent_key == 'prediction_pae_measurement' and key == 'source'
        if value.startswith('runs:///'):
            reference = value.removeprefix('runs:///')
            local_ref = str(job.get('local_reference') or '') + '/'
            if reference.startswith(local_ref):
                relative = reference[len(local_ref):]
            elif (source_prefix and reference.startswith(source_prefix)
                  and (pae_source or key in {'complex_pdb', 'binder_pdb', 'target_pdb'})):
                return source_artifact(reference)
            else:
                # Other run references are origin provenance. The collected
                # snapshot carries no local copy of those files.
                return 'worker-path://' + str(job['node_id']) + '/' + reference
        elif value.startswith('run:///'):
            relative = value.removeprefix('run:///')
        elif remote_root and value.startswith(remote_root + '/'):
            relative = value[len(remote_root) + 1:]
        elif value in artifacts:
            relative = value
        elif not value.startswith('/') and value.startswith(('artifacts/', 'outputs/')) and Path(value).suffix:
            if pae_source and source_prefix:
                return source_artifact(source_prefix + value)
            relative = value
        if relative:
            if relative in {collection, 'metadata.json', 'input.json', 'result.json'}:
                return str(directory / relative)
            # Artifact actions are asynchronous. Persist the command identity
            # when it is first issued so the next poll can wait for that same
            # transfer instead of scheduling a duplicate command every cycle.
            path = _artifact(
                batch, batch['cluster_job_id'], relative, user, directory,
                persist_transfers=persist_transfers,
            )
            if path is None:
                missing.add(relative)
                return value
            return str(path)
        if value.startswith('/'):
            # Retain machine-qualified provenance for non-output paths; never
            # treat an execution worker's accepted-input/cache paths as local.
            return 'worker-path://' + str(job['node_id']) + value
        return value
    if retain_worker_artifacts:
        if any(row.get(key) for row in rows for key in ("target_pdb", "complex_pdb", "binder_pdb")):
            raise ValueError("A worker-local assessment must publish a table without coordinate files.")
        rewritten = rows
    else:
        rewritten = rewrite(rows)
    if missing:
        return 'collecting', None, job
    # Keep the verified source collection intact and publish a separately
    # rebased snapshot beside it. This supports end-of-run accepted-only files
    # as well as the normal full-candidate collection.
    rebased = directory / collection_path.with_name(collection_path.stem + '.collected.jsonl')
    rebased.parent.mkdir(parents=True, exist_ok=True)
    rebased.write_text(''.join(json.dumps(r) + '\n' for r in rewritten))
    transfers = [batch.get('transfers', {}), batch.get('source_artifacts', {}).get('transfers', {})]
    batch['output_transfer_bytes'] = sum(t.get('bytes', 0) for artifact_set in transfers for t in artifact_set.values())
    partial = partial or (retain_worker_artifacts and result.get('scientific_status') == 'partial')
    return ('partial' if partial else 'completed'), {'run_dir': str(directory), 'candidates_jsonl': str(rebased),
                         'candidate_count': len(rows), 'source_run_id': metadata.get('run_id') or job.get('local_ref'),
                         'source_provenance': dict(metadata=metadata, input=json.loads(paths['input.json'].read_text()),
                             result_metrics=result.get('metrics', {}), native_execution=receipt,
                             candidate_summary=copy.deepcopy(job.get('candidate_summary') or {}))}, job | {'metadata': metadata, 'native_execution': receipt}


def cancel(batch, *, owner_id, project_id, allow_development=False):
    return Store().action(
        batch['cluster_job_id'], 'cancel', {},
        actor(owner_id, project_id, allow_development=allow_development),
    )


def cancel_pending_artifact_transfers(batch, *, owner_id, project_id, allow_development=False):
    """Stop queued result downloads while retaining the producer's native run."""
    return Store().cancel_pending_artifact_transfers(
        batch['cluster_job_id'],
        actor(owner_id, project_id, allow_development=allow_development),
    )
