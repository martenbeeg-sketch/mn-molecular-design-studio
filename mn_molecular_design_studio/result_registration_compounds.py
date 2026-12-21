"""Recheck the score table, selected pose or exact ranked compound and docked receptor."""
from __future__ import annotations

from collections import Counter

from . import bulk_screening_results as bulk, docking_results as docking
from . import molecular_database_ingest as ingest
from .molecular_database import _id, _json
from .result_registration import Entry, _check_file


def _poses(root, rows):
    table = _check_file(root, root / "artifacts/docking_scores.csv")
    for path in ("artifacts/input/compound_set.json", "artifacts/input/compounds.tsv", "input/compounds.tsv"):
        if (root / path).exists():
            _check_file(root, root / path)
    compounds = ingest._run_input_compounds(root)
    counts = Counter(str(item.get("compound_id") or "").strip() for item in compounds)
    identities = docking.compound_identity_map(compounds)
    with table.open(newline="", encoding="utf-8-sig", errors="replace") as stream:
        matches = {r["_score_row_index"]: r for r in docking.pose_rows(
            stream, lambda raw: docking.local_pose(root, raw), identities=identities)}
    metadata = ingest._read(root / "metadata.json")
    for shown in rows:
        index = shown.get("_score_row_index")
        row = matches.pop(index, None)
        if type(index) is not int or not row or any(
                shown.get(k) != v for k, v in row.items() if k not in ("_pose_label", "smiles", "compound_name")):
            raise ValueError("A pose or score row changed or is missing. Refresh the run.")
        compound = str(row.get("compound_id") or row.get("compound") or "").strip()
        smiles = row["smiles"]
        if not compound or not smiles or counts[compound] > 1:
            raise ValueError("The pose does not have a unique compound ID and SMILES.")
        if any(value and value != smiles for value in (shown.get("smiles"), identities.get(compound, {}).get("smiles"))):
            raise ValueError("The pose and input compound have conflicting SMILES.")
        if str(row.get("status", "")).casefold() in {"error", "failed", "cancelled", "skipped"}:
            raise ValueError("Failed or skipped poses cannot be saved.")
        if row.get("legacy_run_id"):
            raise ValueError("Open the original docking run to verify this pose’s receptor.")
        pose = _check_file(root, row["_pose_file"])
        checksum = ingest._file_sha256(pose)
        tool = metadata.get("tool") or row.get("engine") or "docking"
        clean = {k: v for k, v in row.items() if not k.startswith("_")}
        clean["compound_id"] = compound
        rank = row.get("pose_rank") or ""
        identity = {"id": _id("pose-", _json([tool, compound, "", row.get("attempt_index"), rank, checksum])),
                    "compound_id": compound, "pose_rank": str(rank), "structure_digest": checksum,
                    "attempt_index": row.get("attempt_index"), "legacy_run_id": ""}
        context = {"row": clean, "workflow_role": "docking", "compound_id": compound, "score_row_index": index,
                   "pose_rank": rank, "pose_id": identity["id"], "pose_identity": identity, "pose_digest": checksum,
                   "model_id": row.get("model_id") or rank, "source_tool": tool, **ingest._calculation_receipt(clean)}
        record = {"name": row["compound_name"], "components": [{"type": "small_molecule", "chain": "L",
                                                                  "smiles": smiles}],
                  "metadata": {"compound_id": compound, "source_smiles": smiles},
                  "files": [{"path": str(pose), "label": f"{tool} · {compound} · row {index + 1}",
                             "validated_content_sha256": checksum, "dimensions": 3,
                             "database_structure_policy": "selected_docking_pose"}]}
        yield Entry((compound, index), record, tool, ingest._numeric(
            {k: v for k, v in clean.items() if k != "compound_id"}), context)


def _ranked(root, rows):
    data = root / bulk.RESULT_DIRECTORY
    table = _check_file(root, data / "docking_scores.parquet")
    for path in (data / "round_history.json", data / "retained_poses.json"):
        if path.exists():
            _check_file(root, path)
    count, selected = bulk._selected_rows(table, [r.get("compound_id") or "" for r in rows])
    history = ingest._read(data / "round_history.json")
    by_rank = {r["_final_rank"]: r for r in selected}
    ordered = []
    for shown in rows:
        current = by_rank.pop(shown["_position"], None)
        if not current or count != shown["_total"] or any(
                current.get(k) != v for k, v in shown.items() if not k.startswith("_")):
            raise ValueError("A ranked compound changed. Refresh the results before saving.")
        if current.get("pose_path"):
            _check_file(root, root / current["pose_path"])
        if current.get("score", current.get("best_score")) is None:
            raise ValueError("The selected record has no score.")
        ordered.append(current)
    for row, rank, score, record in bulk._validated_records(root, ordered):
        if row.get("pose_path") and not record["files"]:
            raise ValueError("A selected pose cannot be verified in the retained poses folder.")
        for item in record["files"]:
            item.pop("content")
            item.update(path=item["external_path"], validated_content_sha256=item["portable_sha256"],
                        database_structure_policy="selected_docking_pose")
        field = str(history.get("score_field") or "score")
        tool = row.get("engine") or history.get("docking_engine") or "screening"
        context = {"row": row, "workflow_role": "docking", "source_tool": tool, "compound_id": row["compound_id"],
                   "units": row.get("score_units") or history.get("score_units"), "final_rank": rank,
                   "library_id": row.get("library_id"), "compound_key": row.get("compound_key"),
                   "primary_ranking_metric": field, "ranking_direction": history.get("score_direction")}
        yield Entry((row["compound_id"], rank), record, tool,
                    {**ingest._numeric({k: row.get(k) for k in ("first_round", "best_round", "original_score_kcal_mol")}),
                     field: score, "final_rank": rank}, context)


def compounds(root, source):
    if source.kind == "pose":
        return list(_poses(root, source.rows)), _check_file(root, root / "artifacts/input/receptor.pdb")
    entries = list(_ranked(root, source.rows))
    receptor = root / bulk.RESULT_DIRECTORY / "receptor.pdb"
    if receptor.exists() or any(entry.record["files"] for entry in entries):
        return entries, _check_file(root, receptor)
    return entries, None
