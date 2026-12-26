"""Full score distributions for authorized runs. No poses are opened or transferred."""
from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
import math

# Explicit opt-in presets, never an inference from the score column name.
CUTOFF_PRESETS = {"classic": ("Classic · Vina", -10.463), "hybrid": ("Hybrid", -14.154)}


@dataclass(frozen=True)
class Distribution:
    numeric: int
    invalid: int
    passing: int
    with_pose: int
    bins: tuple
    counts: tuple


def _batches(table, archival, field):
    import numpy as np

    if archival:
        import pyarrow.compute as pc
        import pyarrow.parquet as pq

        parquet = pq.ParquetFile(table)
        columns = ["score", "pose_path"]
        if not set(columns) <= set(parquet.schema.names):
            raise ValueError("The score archive needs scores and retained pose references.")
        for batch in parquet.iter_batches(columns=columns, batch_size=65536):
            values = batch.column(0).to_numpy(zero_copy_only=False).astype(float, copy=False)
            has_pose = pc.fill_null(pc.not_equal(batch.column(1), ""), False)
            yield values, has_pose.to_numpy(zero_copy_only=False)
    else:
        from .docked_pose_shortlist import score

        with table.open(encoding="utf-8-sig", newline="") as stream:
            delimiter = "\t" if "\t" in stream.readline() else ","
            stream.seek(0)
            rows = csv.DictReader(stream, delimiter=delimiter)
            values = []
            for row in rows:
                values.append(score(row.get(field)))
                if len(values) == 65536:
                    yield np.asarray(values, dtype=float), True
                    values = []
            if values:
                yield np.asarray(values, dtype=float), True


@lru_cache(maxsize=48)
def _distribution(table, version, archival, field, direction, threshold):
    """Two bounded passes, including ties at the cutoff. Cache only aggregate results."""
    import numpy as np

    numeric = invalid = passing = retained = 0
    low, high = math.inf, -math.inf
    for values, available in _batches(table, archival, field):
        valid = np.isfinite(values)
        numeric += int(valid.sum())
        invalid += len(values) - int(valid.sum())
        if not valid.any():
            continue
        low = min(low, values[valid].min())
        high = max(high, values[valid].max())
        if threshold is not None:
            valid &= values <= threshold if direction == "lower" else values >= threshold
        passing += int(valid.sum())
        retained += int((valid & available).sum())
    if not numeric:
        return Distribution(0, invalid, 0, 0, (), ())
    bounds = np.histogram_bin_edges([low, high], bins=30)
    counts = np.zeros(30, dtype=int)
    for values, _ in _batches(table, archival, field):
        counts += np.histogram(values[np.isfinite(values)], bins=bounds)[0]
    return Distribution(numeric, invalid, passing, retained, tuple(bounds[:-1]), tuple(counts))


def distribution(profile, field, direction, threshold):
    table = profile["table"]
    stat = table.stat()
    return _distribution(table, (stat.st_ino, stat.st_mtime_ns, stat.st_size),
                         profile["archival"], field, direction, threshold)


def run_estimate(graph, key, owner_id, project_id):
    from .auth import development_user, list_users
    from .candidate_execution import node_policy
    from .docked_pose_shortlist import prepare_sources

    nodes = {n["id"]: n["data"] for n in graph["nodes"]}
    params = nodes[key]["params"]
    if not params.get("docking_sources") or params.get("pose_input", "Docking scores") != "Docking scores":
        return ""
    user = next((u for u in list_users() if u["id"] == owner_id and not u["disabled"]), None)
    if not user and owner_id == development_user()["id"]:
        user = development_user()
    if not user or not project_id:
        return ""
    total = passing = available = 0
    cutoffs = []
    limit = params["pose_limit_per_run"]
    for rule, profile in prepare_sources(params, user, project_id):
        if rule["threshold"] is None:
            return ""
        d = distribution(profile, rule["field"], rule["direction"], rule["threshold"])
        total += d.numeric
        passing += d.passing
        available += min(limit, d.with_pose) if limit else d.with_pose
        sign = "≤" if rule["direction"] == "lower" else "≥"
        cutoffs.append(f'{profile["mode"] or rule["field"]} {sign} {rule["threshold"]:g}')
    parts = [*cutoffs, f"{passing:,} of {total:,} scores pass", f"up to {available:,} poses"]
    for edge in graph["edges"]:
        if edge["source"] != key:
            continue
        data = nodes[edge["target"]]
        if data["kind"] == "docked_pose_assess" and data.get("enabled", True):
            policy = node_policy(graph, data)
            if policy["mode"] == "sharded":
                size = policy["batch_size"]
                parts.append(f'up to {math.ceil(available / size):,} assessment batches of {size:,}')
    return " · ".join(parts)
