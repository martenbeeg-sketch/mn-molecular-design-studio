"""Bounded, streaming reads of score-ordered external screening tables."""
from __future__ import annotations

import math
from pathlib import Path


FILES = {"scores": "docking_scores.parquet", "failures": "failed_compounds.parquet",
         "rounds": "round_history.json", "convergence": "score_convergence.json",
         "manifest": "external_results.json", "model": "model.pt"}


def result_file(run_dir, user, kind):
    from mn_molecular_design_studio.molecular_database_results import _authorized_run
    from mn_molecular_design_studio.bulk_screening_results import RESULT_DIRECTORY
    selected = _authorized_run(run_dir, user)[0]
    if kind not in FILES:
        raise FileNotFoundError("Screening result file not found.")
    root = selected / RESULT_DIRECTORY
    path = root / FILES[kind]
    if not path.is_file() or not path.resolve().is_relative_to(root.resolve()):
        raise FileNotFoundError("Screening result file not found.")
    return path


def query_results(run_dir, user, *, offset=0, limit=100, query="", score_min=None,
                  score_max=None, compound_ids=None):
    """Preserve cumulative docking rank; never load the entire result table.

    Unfiltered pages skip whole Parquet row groups using metadata. Filtered
    pages scan only until the requested page plus one matching row is found.
    Their total is deliberately unknown rather than forcing a complete scan.
    """
    import pyarrow.parquet as pq
    if type(offset) is not int or offset < 0 or type(limit) is not int or not 1 <= limit <= 1000:
        raise ValueError("Use a non-negative offset and page size between 1 and 1,000.")
    for value in (score_min, score_max):
        if value is not None and not math.isfinite(value):
            raise ValueError("Score bounds must be finite.")
    if score_min is not None and score_max is not None and score_min > score_max:
        raise ValueError("score_min cannot exceed score_max.")
    ids = set(compound_ids or [])
    text = str(query).strip().casefold()
    filtered = bool(text or ids or score_min is not None or score_max is not None)
    path = result_file(run_dir, user, "scores")
    parquet = pq.ParquetFile(path)
    total = parquet.metadata.num_rows
    rows, rank_base, matched = [], 0, 0
    for group in range(parquet.metadata.num_row_groups):
        count = parquet.metadata.row_group(group).num_rows
        if not filtered and rank_base + count <= offset:
            rank_base += count
            continue
        for batch in parquet.iter_batches(batch_size=2048, row_groups=[group]):
            for index, row in enumerate(batch.to_pylist()):
                rank = rank_base + index + 1
                if not filtered:
                    if rank <= offset:
                        continue
                else:
                    if ids and str(row.get("compound_id")) not in ids:
                        continue
                    if text and not any(text in str(row.get(key) or "").casefold()
                                        for key in ("compound_id", "compound_name", "name", "smiles")):
                        continue
                    score = row.get("score", row.get("best_score"))
                    if score_min is not None or score_max is not None:
                        if score is None or not math.isfinite(float(score)):
                            continue
                        if score_min is not None and float(score) < score_min:
                            continue
                        if score_max is not None and float(score) > score_max:
                            continue
                    matched += 1
                    if matched <= offset:
                        continue
                rows.append({**row, "rank": rank})
                if len(rows) > limit:
                    return _page(rows, offset, limit, total, filtered, parquet.schema_arrow.names)
            rank_base += batch.num_rows
    return _page(rows, offset, limit, total, filtered, parquet.schema_arrow.names)


def _page(rows, offset, limit, total, filtered, columns):
    has_more = len(rows) > limit
    return {"items": rows[:limit], "offset": offset, "limit": limit, "has_more": has_more,
            "next_offset": offset + limit if has_more else None,
            "total": None if filtered else total, "source_total": total,
            "ranking": "cumulative docking score order", "columns": ["rank", *columns]}


def retained_pose_shortlist(run_dir, user, *, pool_limit=10000, cluster_limit=25,
                            members_per_cluster=3, similarity=0.6, score_min=None, score_max=None):
    """Preview score-ordered Tanimoto clusters while keeping exact pose references."""
    import pyarrow.parquet as pq
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    for name, value, maximum in (("Ranked pool", pool_limit, 200000),
                                 ("Cluster count", cluster_limit, 100),
                                 ("Members per cluster", members_per_cluster, 10)):
        if type(value) is not int or not 1 <= value <= maximum:
            raise ValueError(f"{name} must be between 1 and {maximum}.")
    if not math.isfinite(similarity) or not 0 < similarity <= 1:
        raise ValueError("Tanimoto similarity must be greater than zero and at most one.")
    if any(value is not None and not math.isfinite(value) for value in (score_min, score_max)):
        raise ValueError("Score cutoffs must be finite.")
    if score_min is not None and score_max is not None and score_min > score_max:
        raise ValueError("Minimum score cannot exceed maximum score.")

    path = result_file(run_dir, user, "scores")
    source = Path(run_dir).resolve()
    if not path.resolve().is_relative_to(source):
        raise FileNotFoundError("The screening score table is outside this run.")
    parquet = pq.ParquetFile(path)
    score_key = "score" if "score" in parquet.schema.names else "best_score"
    fields = ["compound_id", "canonical_isomeric_smiles", "smiles", "pose_path", score_key, "score_units", "score_field"]
    columns = [name for name in fields if name in parquet.schema.names]
    if not {"compound_id", "pose_path", score_key}.issubset(columns):
        raise ValueError("The saved screening table does not identify retained poses and scores.")
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=True,
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen())
    rows, fingerprints, seen = [], [], set()
    excluded_identity = 0
    rank = 0
    for batch in parquet.iter_batches(batch_size=2048, columns=columns):
        for row in batch.to_pylist():
            rank += 1
            if not row.get("pose_path"):
                continue
            score = row.get(score_key)
            if not isinstance(score, (int, float)) or not math.isfinite(score):
                continue
            if (score_min is not None and score < score_min) or (score_max is not None and score > score_max):
                continue
            molecule = Chem.MolFromSmiles(row.get("canonical_isomeric_smiles") or row.get("smiles") or "")
            if molecule is None or not molecule.GetNumHeavyAtoms() or not row.get("compound_id"):
                excluded_identity += 1
                continue
            identity = Chem.MolToSmiles(molecule, isomericSmiles=True)
            if identity in seen:
                continue
            seen.add(identity)
            rows.append({**row, "rank": rank, "canonical_isomeric_smiles": identity, "score": float(score)})
            fingerprints.append(generator.GetFingerprint(molecule))
            if len(rows) == pool_limit:
                break
        if len(rows) == pool_limit:
            break

    remaining = list(range(len(rows)))
    clusters = []
    retained_root = (path.parent / "retained_poses").resolve()
    while remaining and len(clusters) < cluster_limit:
        indices = remaining
        leader = indices[0]
        matches = DataStructs.BulkTanimotoSimilarity(fingerprints[leader], [fingerprints[i] for i in indices])
        members, remaining = [], []
        # A compound belongs to the first compatible leader in docking order.
        for index, coefficient in zip(indices, matches, strict=True):
            if coefficient >= similarity:
                members.append((index, coefficient))
            else:
                remaining.append(index)
        preview = []
        for index, coefficient in members[:members_per_cluster]:
            row = rows[index]
            pose = (source / row["pose_path"]).resolve()
            available = retained_root.is_relative_to(source) and pose.is_relative_to(retained_root) and pose.is_file()
            preview.append({**row, "pose_path": pose.relative_to(source).as_posix() if available else "",
                            "pose_available": available, "similarity_to_leader": coefficient})
        clusters.append({"cluster": len(clusters) + 1, "size_in_pool": len(members), "members": preview})
    return {"pool_count": len(rows), "unassigned_count": len(remaining), "excluded_unresolved_identity": excluded_identity,
            "similarity": similarity, "fingerprint": "Morgan feature, radius 2, 1024 bits, chirality",
            "ranking": "recorded order within one screening run", "clusters": clusters}
