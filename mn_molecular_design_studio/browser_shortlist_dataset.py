"""Turn exact, currently readable browser picks into a private Results dataset."""
from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
from pathlib import Path

from . import browser_shortlist as lists, datasets, md_browser, screening_index
from .browser_selection import model_options, model_reference


@dataclass
class Selection:
    user_id: str
    entries: list = field(default_factory=list)
    screens: dict = field(default_factory=dict)
    studies: dict = field(default_factory=dict)
    files: dict = field(default_factory=dict)
    sources: dict = field(default_factory=dict)

    def include(self, entry, sid="", digest=None):
        row = entry["result"]
        self.entries.append(entry)
        self.sources.setdefault(row["molecule_id"], row["group_id"])
        if sid:
            version = (row["molecule_id"], digest)
            if self.files.setdefault(sid, version) != version:
                raise ValueError("The selected results disagree about the same file. Review them individually.")


def snapshots(database, user, index, outcome, reader_for):
    available = {}
    # Separate analysis runs can reference a pose held only in the production bundle.
    observations = md_browser.study_observations(database, user, outcome)
    for observation in sorted(observations, key=lambda row: row["namespace"] != "md.production"):
        context = observation["context"]
        reader = reader_for(database, user, index, outcome, observation)
        study = md_browser.matching_study(reader, outcome)
        for ref in md_browser.snapshot_references(study, context.get("source_production_run_id"),
                                                  replica=context.get("replica_index")):
            if ref.get("sha256") and Path(ref["path"]).suffix.lower() in {".pdb", ".cif"}:
                if "topology" in ref["label"].lower() and context.get("replica_index") is not None:
                    ref = {**ref, "label": f"{ref['label']} · Replica {context['replica_index']}"}
                available.setdefault(ref["sha256"], (ref, reader))
    if not available:
        raise ValueError("A selected MD study has no verified structure snapshot. Uncheck it to continue.")
    return available


def resolve(database, user, picks, items, filters, cache, options, reader_for):
    """Refresh permissions, result versions and screen registrations on each confirmation."""
    selection = Selection(user["id"])
    results = [p for p in picks if p.kind in {"result", "model"}]
    poses = [p for p in picks if p.kind in {"screen", "pose"}]
    changed = "An item changed or is no longer available. Reopen the shortlist and check your selection."
    if not picks or len(results) + len(poses) != len(picks):
        raise ValueError(changed)
    if results or any(p.kind == "pose" for p in poses):
        index = cache.get_index(database, user, **options)
    if results:
        summaries, versions = lists.selection_entries(results, items, cache, database, index)
        for pick in results:
            identifier = pick.key.removeprefix("result:")
            summary = summaries.get(identifier)
            if not summary:
                raise ValueError(changed)
            outcome = summary["outcome"]
            if outcome["outcome_kind"] == "Dynamics":
                selection.studies[pick] = snapshots(database, user, index, outcome, reader_for)
                selection.entries.append(summary)
                continue
            sid = pick.ref[1] if pick.ref else ""
            version = versions.get((identifier, sid))
            if pick.ref:
                source = summary if pick.ref[0] == identifier else version
                if not source or model_reference(source, sid) != pick.ref:
                    raise ValueError(changed)
            if sid:
                if not version or model_reference(version, sid)[1:] != pick.ref[1:]:
                    raise ValueError(changed)
                selection.include(version, sid, pick.ref[-1])
            else:
                models = model_options(summary)
                if not models:
                    selection.include(summary)
                for key, row in models.items():
                    selection.include({**summary, "result": row}, key, row.get("model_digests", {}).get(key))
    if poses:
        groups = {}
        if any(p.kind == "screen" for p in poses):
            ready, _, _ = screening_index.campaigns(database.root, user, filters)
            groups = {"visible": ready}
        found = lists.resolve_poses(poses, groups, database, user, filters, measurements=True)
        if len(found) != len(poses):
            raise ValueError(changed)
        for pick, row in found.items():
            if pick.kind == "screen":
                selection.screens[pick] = row
            else:
                run = index["evidence_runs"].get(("molecule_observations", pick.key))
                selection.include({"result": {**row, "run_key": run}, "outcome": {"outcome_kind": "Binding/docking"}},
                                  row["structure_id"], row["checksum"])
    return selection


def _screen_record(user, pick, row, coordinates, data):
    code, smiles = row["identity"]
    record = {"name": code, "components": [{"type": "small_molecule", "chain": "L", "smiles": smiles}],
              "metadata": {"compound_id": code, "dataset_origins": ["Docking"]}}
    if coordinates:
        locator = row["pose"]
        if data is None:
            data = screening_index.pose_bytes(user, locator)
        if not data or hashlib.sha256(data).hexdigest() != row["checksum"]:
            raise ValueError("The saved pose could not be verified. Try saving without model and pose files.")
        record["files"] = [{"name": "pose" + Path(locator["artifact"]).suffix, "content": data,
                            "source_sha256": row["checksum"], "source_screen_key": pick.key,
                            "label": f"{code} · {row['engine']} · {row['candidate']}"}]
    return record


def _snapshot_record(ref, reader):
    from .dataset_imports import structure_records

    text = reader.text(ref["path"], "MD structure snapshot", expected=ref["sha256"])
    if not text or hashlib.sha256(text.encode()).hexdigest() != ref["sha256"]:
        raise ValueError("This MD snapshot is unavailable or changed. Choose another snapshot.")
    record, = structure_records(text.encode(), Path(ref["path"]).name)
    record.setdefault("metadata", {})["dataset_origins"] = ["Analysis"]
    record["files"][0].update(label=ref["label"], source_sha256=ref["sha256"])
    return record


def create(database, user, name, selection, *, coordinates=True, snapshots=None):
    if user["id"] != selection.user_id or database.root.resolve() != (screening_index.app_home() / "database").resolve():
        raise PermissionError("Reuse is only available in your Studio library.")
    if not name.strip() or not (selection.sources or selection.screens or selection.studies):
        raise ValueError("Choose at least one result and enter a dataset name.")
    screens = selection.screens
    data = [None] * len(screens)
    if coordinates and screens:
        data = screening_index.registered_poses(user, [(r["run"], r["candidate"], r["pose"]) for r in screens.values()])
    extra = [_screen_record(user, pick, row, coordinates, content)
             for (pick, row), content in zip(screens.items(), data)]
    for pick, choices in selection.studies.items():
        key = (snapshots or {}).get(pick)
        if key not in choices:
            raise ValueError("Choose a verified snapshot for each study.")
        extra.append(_snapshot_record(*choices[key]))
    files, digests = [], {}
    if coordinates and selection.files:
        with database.connection() as connection:
            rows = database.selection_structures(connection, user, selection.files)
        for sid, (mid, digest) in selection.files.items():
            if not digest:
                raise ValueError("A selected file has no checksum. Save without model and pose files to continue.")
            files.append((rows[sid]["group_id"], mid, sid))
            digests[sid] = digest
    return datasets.create_dataset(database, user, name.strip(), from_results=True, molecule_ids=list(selection.sources),
        source_groups=selection.sources, source_structures=files, extra_records=extra, expected_digests=digests,
        **datasets.result_provenance(selection.entries))
