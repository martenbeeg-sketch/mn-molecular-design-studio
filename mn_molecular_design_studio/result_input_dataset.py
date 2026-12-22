"""Create a personal, portable input dataset from an explicit Results selection."""
import hashlib
from pathlib import Path

from . import dataset_handoff_ui as handoff, datasets, molecule_imports, result_continuation
from .result_evaluation_store import digest


def _has_protein(entry):
    return any(c.get("type") == "protein" and c.get("sequence") for c in entry.record["components"])


def counts(plan):
    if plan.source.kind in ("pose", "ranking"):
        return {"small_molecule": len({_identity(e) for e in plan.entries}),
                **({"structure": 1} if plan.receptor_digest else {})}
    proteins = {_identity(e) for e in plan.entries if _has_protein(e)}
    structures = sum(bool(e.record.get("files")) for e in plan.entries)
    return {k: v for k, v in (("protein", len(proteins)), ("structure", structures)) if v}


def _identity(entry):
    return molecule_imports.canonical_components(entry.record["components"])[1]


def _coordinates(path, checksum, label, reference, received):
    if received is None:
        path = Path(path)
        if path.stat().st_size > molecule_imports.MAX_BYTES:
            raise ValueError("This structure is too large for the dataset picker.")
        data = path.read_bytes()
    else:
        suffix, data = received[checksum]
        path = Path("structure" + suffix)
    if not data or hashlib.sha256(data).hexdigest() != checksum:
        raise ValueError("A structure changed. Review the selection again.")
    # File-based downstream tools may take the first model. Never substitute it for another.
    record, = molecule_imports.parse_structure(data, path.name, include_ligands=False, require_model_selection=True)
    file = {"name": "structure" + path.suffix, "content": data, "source_sha256": checksum,
            "result_input": reference, "label": label}
    return record["components"], file


def _records(plan, received=None):
    records = {}
    compounds = plan.source.kind in ("pose", "ranking")
    for e in plan.entries:
        identifier = _identity(e)
        if identifier not in records:
            metadata = {"dataset_input": True, "result_inputs": []}
            if compounds:
                metadata["compound_id"] = e.identity[0]
            records[identifier] = {"name": e.record["name"], "components": e.record["components"],
                                   "metadata": metadata, "files": []}
        record = records[identifier]
        ref = digest([plan.revision, e.identity])
        record["metadata"]["result_inputs"].append(ref)
        if not compounds and e.record.get("files"):
            primary = e.record["files"][0]
            label = str(e.identity[0])
            if e.context.get("model_id"):
                label += " · model " + str(e.context["model_id"])
            _, coordinates = _coordinates(primary.get("path"), primary["validated_content_sha256"],
                                          label, ref, received)
            record["files"].append(coordinates)
    if compounds and plan.receptor_digest:
        ref = digest([plan.revision, "receptor"])
        components, coordinates = _coordinates(plan.receptor, plan.receptor_digest, "Source receptor", ref, received)
        if not any(c["type"] == "protein" for c in components):
            raise ValueError("The source receptor does not contain a usable protein chain.")
        records["receptor"] = {"name": "Source receptor", "components": components, "files": [coordinates],
                               "metadata": {"dataset_input": True, "result_inputs": [ref]}}
    return list(records.values())


def create(database, user, reviewed, name, *, token=None):
    if not handoff.writable(database):
        raise PermissionError("Open your writable Studio library to create a private dataset.")
    received = None
    if reviewed.source.peer:
        from .result_peer import review

        plan, received = review(reviewed.source, user, token, reviewed.revision, inputs=True)
        if plan.entries != reviewed.entries or plan.receptor_digest != reviewed.receptor_digest:
            raise ValueError("The selection changed before the inputs were prepared.")
    else:
        plan = result_continuation.current(reviewed.source, reviewed.revision, user)
    if not counts(plan):
        raise ValueError("This selection has no usable inputs.")
    from .result_links import plan_key

    group = datasets.create_dataset(database, user, name, from_results=True, extra_records=_records(plan, received),
                                    source_job=plan_key(database, plan))
    return group["id"], datasets.source_revision(group), group["updated_at"]


def inputs(database, user, project, plan, receipt):
    group_id, version, updated = receipt
    group = database.group(group_id, user, write=True)
    if (group["visibility"] != "personal" or group["owner_id"] != user["id"]
            or datasets.source_revision(group) != version or group["updated_at"] != updated):
        raise ValueError("The prepared dataset has changed. Prepare the inputs again.")
    group, available = handoff.inputs(database, user, project, group_id)
    expected = counts(plan)
    choices = {k: available.get(k, []) for k in expected}
    if {k: len(v) for k, v in choices.items()} != expected:
        raise ValueError("The available inputs no longer match the selected records.")
    entries = {digest([plan.revision, e.identity]): e for e in plan.entries}
    order = {ref: i for i, ref in enumerate(entries)}
    receptor = digest([plan.revision, "receptor"])
    order[receptor] = len(entries)
    for kind, rows in choices.items():
        if kind == "structure":
            required = ({receptor: plan.receptor_digest} if plan.receptor_digest else {
                ref: e.record["files"][0]["validated_content_sha256"]
                for ref, e in entries.items() if e.record.get("files")})
        else:
            required = {ref: _identity(e) for ref, e in entries.items()
                        if kind == "small_molecule" or _has_protein(e)}
        ranked = []
        for row in rows:
            if kind == "structure":
                context = row["structures"][0]["context"]
                refs = [context.get("result_input")]
                identity = context.get("content_sha256")
            else:
                refs = row["metadata"].get("result_inputs", [])
                identity = molecule_imports.canonical_components(row["components"])[1]
            if not refs or not identity or any(required.pop(ref, None) != identity for ref in refs):
                raise ValueError("The source of these inputs has changed.")
            ranked.append((min(order[ref] for ref in refs), row))
        if required:
            raise ValueError("A selected input is missing from this dataset.")
        choices[kind] = [row for _, row in sorted(ranked)]
    return group, choices
