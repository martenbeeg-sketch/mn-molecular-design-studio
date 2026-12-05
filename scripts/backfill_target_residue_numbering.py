"""Audit and backfill retained target numbering from verified Studio lineage."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re

from mn_molecular_design_studio.auth import list_users
from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
from mn_molecular_design_studio.dataset_inventory import structure_accession
from mn_molecular_design_studio.molecular_database import MolecularDatabase, _json, _now
from mn_molecular_design_studio.target_residue_numbering import (
    FIELD, author_labels, build_sequence_numbering, build_target_residue_numbering, map_to_verified_target,
    protein_residue_inventory,
)


@dataclass
class Entry:
    row: dict
    context: dict
    origin: dict
    accession: str
    digest: str
    input: bool

    @property
    def path(self):
        return Path(self.row["path"])

    @property
    def identifier(self):
        return self.row["id"]

    @property
    def recorded_parent(self):
        preparation = self.context.get("preparation_history") or {}
        version = self.context.get("input_version") or {}
        return (self.context.get("target_structure_digest") or preparation.get("source_sha256")
                or version.get("source_sha256") or "")

    @property
    def parent_id(self):
        return self.context.get("target_structure_id") or self.context.get("derived_from_structure_id")

    @property
    def deposited(self):
        version = self.context.get("input_version") or {}
        if self.input and self.accession and version.get("order") == 0:
            steps = (self.context.get("preparation_history") or {}).get("steps") or []
            return len(steps) == 1 and steps[0].get("label") in {"Original PDB import", "Deposited structure import"}
        return False

    @property
    def coordinate_reference(self):
        return self.input and self.context.get("input_role") in {"target", "receptor", "source_structure"}


def existing_entries(library):
    with library.connection() as connection:
        rows = connection.execute("""
            SELECT s.*, g.name AS group_name, g.origin, g.owner_id, mm.metadata
            FROM molecule_structures s
            JOIN molecule_groups g ON g.id=s.group_id
            JOIN molecule_members mm ON mm.group_id=s.group_id AND mm.molecule_id=s.molecule_id
            WHERE lower(s.format) IN ('pdb', 'ent', 'cif', 'mmcif')
        """).fetchall()
    result = []
    for row in rows:
        context, origin, metadata = (json.loads(row[name]) for name in ("context", "origin", "metadata"))
        policy = context.get("database_structure_policy")
        input_group = origin.get("dataset_registration", {}).get("role") == "inputs"
        input_group |= origin.get("collection_kind") in {"inputs", "reference"}
        input_role = context.get("input_role") in {"target", "receptor", "source_structure"}
        is_input = (input_group or input_role) and policy not in {"best_prediction", "accepted_design", "best_docking_pose"}
        is_input &= not context.get("saved_selection") and not origin.get("project_deleted")
        result.append(Entry(dict(row), context, origin, structure_accession(context, metadata),
            context.get("portable_sha256") or context.get("sha256") or context.get("content_sha256") or "", bool(is_input)))
    return result


def _identity(library, entry, *, original):
    content = library._verified_structure_content(entry.row, entry.path)
    if not entry.digest or hashlib.sha256(content).hexdigest() != entry.digest:
        raise ValueError("The reference coordinates have no verified saved digest.")
    chains = protein_residue_inventory(content, entry.path.name)
    reference = entry.accession if original else "Recorded target input"
    if re.search(r"idr_sequence_carrier", entry.path.name, re.IGNORECASE):
        reference = "Recorded sequence positions"
    return build_target_residue_numbering(content, entry.path.name, content, entry.path.name,
                                          {chain: chain for chain in chains}, reference_label=reference)


def verified_external_references(path):
    if path is None:
        return {}, {}
    sequence, deposited = {}, {}
    for item in json.loads(path.read_text()):
        coordinates = Path(item["coordinates"])
        content = coordinates.read_bytes()
        digest = hashlib.sha256(content).hexdigest()
        if digest != item["coordinate_sha256"]:
            raise ValueError(f"{coordinates.name} does not match its recorded SHA-256.")
        if item.get("sequence"):
            numbering = build_sequence_numbering(content, coordinates.name, chain=item["chain"],
                start=item["start"], sequence=item["sequence"], reference_label=item["label"],
                provenance=item["provenance"])
            sequence[digest] = coordinates, numbering
        else:
            from mn_molecular_design_studio.target_registration import reference_context

            accession = item["accession"]
            if reference_context(path=coordinates)["target_pdb_id"] != accession:
                raise ValueError(f"The deposited reference must declare {accession} in its coordinate header.")
            chains = protein_residue_inventory(content, coordinates.name)
            numbering = build_target_residue_numbering(content, coordinates.name, content, coordinates.name,
                {chain: chain for chain in chains}, reference_label=accession)
            deposited[accession] = coordinates, {**numbering, "reference_source": item["provenance"]}
    return sequence, deposited


def graph_recorded_target_digest(entry, current):
    """Recover the checksum recorded when the exact pipeline target was staged."""
    from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path

    if entry.path.name != f"target-{current[:16]}{entry.path.suffix}":
        return False
    node_directory = entry.path.parent
    if node_directory.parent.name != "pipeline_inputs" or node_directory.parent.parent.name != "artifacts":
        return False
    state = node_directory.parent.parent.parent / "graph_execution.json"
    try:
        recorded = json.loads(state.read_text())["nodes"][node_directory.name]["output"]["target"]
        original = resolve_stored_path(recorded["target_pdb"], run_dir=state.parent, must_exist=True)
    except (OSError, ValueError, KeyError):
        return False
    return (original is not None and original.resolve() == entry.path.resolve()
            and recorded.get("identity", {}).get("source_sha256") == current)


def reconcile(library, *, references=None):
    external_sequences, external_structures = verified_external_references(references)
    records = existing_entries(library)
    inputs_by_digest = defaultdict(list)
    by_id = {entry.identifier: entry for entry in records}
    for entry in records:
        if entry.input and entry.digest and entry.path.is_file():
            inputs_by_digest[entry.digest].append(entry)
    originals = defaultdict(dict)
    known = {}
    conflicts = set()

    def remember(digest, mapping):
        existing = known.setdefault(digest, mapping)
        if (existing["reference_sha256"], existing["residues"]) != (mapping["reference_sha256"], mapping["residues"]):
            conflicts.add(digest)

    for entry in records:
        if entry.deposited and entry.path.is_file():
            try:
                remember(entry.digest, _identity(library, entry, original=True))
                originals[entry.accession][entry.digest] = entry
            except (OSError, RuntimeError, ValueError):
                continue
        direct = entry.context.get(FIELD)
        if direct:
            try:
                author_labels(direct, entry.digest)
                remember(entry.digest, direct)
            except ValueError:
                pass
        for digest, mapping in (entry.context.get("target_numbering_maps") or {}).items():
            try:
                if mapping.get("reference_sha256") == entry.digest:
                    author_labels(mapping, digest)
                    remember(digest, mapping)
            except ValueError:
                pass

    def upstream(entry):
        if entry.parent_id:
            parent = by_id.get(entry.parent_id)
            if parent and (not entry.recorded_parent or entry.recorded_parent == parent.digest) and parent.path.is_file():
                return parent
        if entry.recorded_parent:
            return next(iter(inputs_by_digest.get(entry.recorded_parent, [])), None)
        if entry.input and entry.accession:
            direct = originals.get(entry.accession, {})
            if len(direct) == 1:
                return next(iter(direct.values()))
        return None

    def inspect(entry, lineage=frozenset()):
        if not entry.digest or entry.identifier in lineage:
            raise ValueError("Missing or circular coordinate lineage.")
        if entry.digest in conflicts:
            raise ValueError("Conflicting saved numbering references identify these coordinates.")
        if entry.digest in known:
            return known[entry.digest]
        if not entry.path.is_file() or entry.path.stat().st_size > 32 * 1024 * 1024:
            raise ValueError("Verified coordinates must be read on their owning workstation.")
        # Verify the exact file before using residue/chain correspondence.
        library._verified_structure_content(entry.row, entry.path)
        parent = upstream(entry)
        chains = entry.context.get("target_chains")
        chains = chains if isinstance(chains, list) and chains else None
        external = external_sequences.get(entry.recorded_parent)
        if entry.input and entry.accession in external_structures:
            external = external_structures[entry.accession]
        if parent is not None and parent.digest != entry.digest:
            parent_map = inspect(parent, lineage | {entry.identifier})
            result = map_to_verified_target(entry.path, parent.path, parent_map, model_chains=chains)
        elif external is not None:
            result = map_to_verified_target(entry.path, *external, model_chains=chains)
        elif entry.coordinate_reference and not entry.recorded_parent:
            result = _identity(library, entry, original=False)
        else:
            raise ValueError("No verified original or explicit target input was recorded.")
        known[entry.digest] = result
        return result

    subjects = [entry for entry in records if not entry.origin.get("_replica_node") and not entry.origin.get("project_deleted")
                and (entry.input or entry.recorded_parent or entry.parent_id)]
    subjects.sort(key=lambda entry: (not entry.input, not entry.deposited, entry.identifier))
    changes, review = [], []
    counters = Counter()
    for entry in subjects:
        if entry.context.get(FIELD):
            counters["already_saved"] += 1
            continue
        if not entry.digest and entry.path.is_file() and entry.path.stat().st_size <= 32 * 1024 * 1024:
            # A path-only historical record can be attached to a map when its
            # coordinates are byte-identical to an independently verified file.
            current = hashlib.sha256(entry.path.read_bytes()).hexdigest()
            if current not in known and inputs_by_digest.get(current):
                try:
                    inspect(inputs_by_digest[current][0])
                except (OSError, RuntimeError, ValueError):
                    pass
            if (current in known and current not in conflicts) or graph_recorded_target_digest(entry, current):
                entry.digest = current
                entry.row = {**entry.row, "context": _json({**entry.context, "content_sha256": current}),
                             "before_recovery_context": entry.row["context"]}
        try:
            mapping = inspect(entry)
        except (OSError, RuntimeError, ValueError) as exc:
            review.append({"structure_id": entry.identifier, "dataset_or_result": entry.row["group_name"],
                           "label": entry.row["label"], "accession": entry.accession, "reason": str(exc)})
        else:
            changes.append((entry, mapping))
            reference = mapping["reference_label"]
            kind = ("sequence_range" if mapping.get("reference_kind") == "sequence_range"
                    else "recorded_input" if reference.startswith("Recorded ") else "author_reference")
            counters[kind] += 1
    return changes, review, counters


def apply_verified(database, actor, changes, backup):
    """Update context under a checked SQL transaction, one map per representation."""
    groups = {}
    accepted, deferred = [], []
    for entry, mapping in changes:
        group_id = entry.row["group_id"]
        if group_id not in groups:
            try:
                database.group(group_id, actor, write=True)
            except (PermissionError, ValueError) as exc:
                groups[group_id] = str(exc)
            else:
                groups[group_id] = ""
        if groups[group_id]:
            deferred.append({"structure_id": entry.identifier, "dataset_or_result": entry.row["group_name"],
                             "label": entry.row["label"], "accession": entry.accession, "reason": groups[group_id]})
        else:
            accepted.append((entry, mapping))
    with backup.open("x") as stream:
        backup.chmod(0o600)
        json.dump([{"id": e.identifier, "previous_context": e.context} for e, _ in accepted], stream)
    with database.connection() as connection:
        connection.execute("BEGIN IMMEDIATE")
        for entry, mapping in accepted:
            author_labels(mapping, entry.digest)
            context = {**entry.context, FIELD: mapping}
            if not any(context.get(field) for field in ("portable_sha256", "sha256", "content_sha256")):
                context["content_sha256"] = entry.digest
                context["numbering_recovery_basis"] = "verified saved coordinates or recorded pipeline checksum"
            changed = connection.execute("""
                UPDATE molecule_structures SET context=? WHERE id=? AND context=?
            """, (_json(context), entry.identifier, entry.row.get("before_recovery_context", entry.row["context"])))
            if changed.rowcount != 1:
                raise ValueError(f"{entry.identifier} changed during review. Repeat the audit before writing.")
        for group_id, issue in groups.items():
            if not issue:
                connection.execute("UPDATE molecule_groups SET updated_at=? WHERE id=?", (_now(), group_id))
    return len(accepted), deferred


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--backup", type=Path)
    parser.add_argument("--references", type=Path)
    parser.add_argument("--actor", help="Studio administrator username or ID for applying the backfill")
    args = parser.parse_args()
    if args.apply and args.backup is None:
        parser.error("--apply requires --backup for the affected metadata")
    library = ReadOnlyLibrary()
    changes, review, counts = reconcile(library, references=args.references)
    applied = 0
    if args.apply:
        actors = [user for user in list_users() if user["role"] == "admin" and not user["disabled"]
                  and (args.actor is None or args.actor in {user["id"], user["username"]})]
        if len(actors) != 1:
            raise ValueError("Provide the active Studio administrator with --actor.")
        applied, deferred = apply_verified(MolecularDatabase(library.root), actors[0], changes, args.backup)
        review.extend(deferred)
    report = {"applied": applied, "planned": len(changes), "counts": dict(counts), "requires_review": review}
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(_json({"applied": applied, "planned": len(changes), "counts": counts, "requires_review": len(review),
                 "review_reasons": Counter(row["reason"] for row in review).most_common(10)}))


if __name__ == "__main__":
    main()
