"""Pair labeled design complexes with measured representatives from a refolding run."""

from copy import deepcopy
from pathlib import Path

import pandas as pd

from mn_molecular_design_studio.cofolding_results import number


BENCHMARK_INPUTS = ("molecule_source", "prediction_af3_cuda", "ipsae", "rosetta_metrics")
BENCHMARK_SELECTION_INPUTS = ("molecule_source", "refold_select", "ipsae", "rosetta_metrics")
FEATURES = {
    "prediction_af3_cuda": ("iptm", "binder_structure_ca_plddt"),
    "ipsae": ("ipsae_min", "ipae_bidirectional", "structure_target_aligned_binder_pose_ca_rmsd"),
    "rosetta_metrics": ("rosetta_interface_dG", "rosetta_interface_sc", "rosetta_interface_dSASA"),
}
FEATURE_COLUMNS = tuple(field for fields in FEATURES.values() for field in fields)
STRUCTURE_COLUMNS = (
    "target_structure_ca_plddt", "structure_target_alignment_ca_rmsd", "structure_target_alignment_ca_count",
    "structure_interface_contact_jaccard", "structure_design_interaction_preservation_fraction",
    "structure_target_interface_residue_preservation_fraction",
)
REPORT_COLUMNS = (
    "design_id", "benchmark_target_id", "experimental_binding", "source_molecule_id",
    "status", "candidate_id", "model_count", "ranking_score", *FEATURE_COLUMNS, *STRUCTURE_COLUMNS, "missing_features",
)


def ensure_portable_structures(database, user, group_id):
    """Keep benchmark coordinates portable on Studio releases with legacy imports."""
    database.group(group_id, user, write=True)
    with database.connection() as connection:
        rows = connection.execute(
            "SELECT id FROM molecule_structures WHERE group_id=? "
            "AND json_extract(context, '$.portable') IS NOT 1", (group_id,),
        ).fetchall()
    for row in rows:
        database.make_structure_portable(user, row["id"])
    return len(rows)


def _prediction_rank(row):
    score = number((row.get("metrics") or {}).get("ranking_score"))
    return score is None, -(score or 0), str(row["candidate_id"])


def _analysis_by_model(rows, model_ids):
    measurements = {}
    for row in rows:
        metrics = row.get("metrics") or {}
        source = (row.get("raw_metadata") or {}).get("source_candidate") or {}
        links = {*row.get("parents", []), metrics.get("analysis_source_candidate_id"), source.get("candidate_id")}
        exact = model_ids.intersection(link for link in links if isinstance(link, str))
        if len(exact) > 1:
            raise ValueError("A benchmark measurement points to more than one refolded model.")
        if exact:
            refold_id = exact.pop()
            if refold_id in measurements:
                raise ValueError("Multiple results from one analysis point to the same benchmark model.")
            measurements[refold_id] = metrics
    return measurements


def summarize(sources):
    """Keep the original cohort, select by native AF3 rank, and join exact model IDs."""
    original_rows = sources.get("molecule_source", [])
    if not original_rows:
        raise ValueError("Choose a labeled Database selection as the benchmark cohort.")
    originals = {row["candidate_id"]: row for row in original_rows}
    by_original = {key: [] for key in originals}
    for row in sources.get("prediction_af3_cuda", []):
        source = (row.get("raw_metadata") or {}).get("source_candidate") or {}
        links = {*row.get("parents", []), source.get("candidate_id"),
                 (source.get("raw_metadata") or {}).get("studio_molecule_id")}
        matching = originals.keys() & {link for link in links if isinstance(link, str)}
        if len(matching) != 1:
            raise ValueError("Each benchmark refold must point to exactly one original design.")
        by_original[matching.pop()].append(row)
    representatives = {key: min(rows, key=_prediction_rank) for key, rows in by_original.items() if rows}
    model_ids = {row["candidate_id"] for row in representatives.values()}
    ipsae = _analysis_by_model(sources.get("ipsae", []), model_ids)
    rosetta = _analysis_by_model(sources.get("rosetta_metrics", []), model_ids)
    selected, report = [], []
    for key, original in originals.items():
        raw = original.get("raw_metadata") or {}
        metadata = raw.get("metadata") or {}
        label = metadata.get("Experimental binding detected")
        design_id = metadata.get("Source design ID") or metadata.get("source_design_id")
        target_id = metadata.get("benchmark_target_id")
        if type(label) is not bool or not design_id or not target_id:
            raise ValueError("Each original design needs a source design ID, benchmark target ID and experimental binding label.")
        record = {"design_id": design_id, "benchmark_target_id": target_id,
                  "experimental_binding": label, "source_molecule_id": key,
                  "model_count": len(by_original[key]), "status": "prediction missing"}
        if key in representatives:
            row = deepcopy(representatives[key])
            selection = (row.get("raw_metadata") or {}).get("refold_selection")
            if selection:
                record["model_count"] = selection["model_count"]
            candidate_id = row["candidate_id"]
            prediction = row.get("metrics") or {}
            metrics_by_stage = (prediction, ipsae.get(candidate_id, {}), rosetta.get(candidate_id, {}))
            measurements = {field: number(metrics.get(field))
                            for fields, metrics in zip(FEATURES.values(), metrics_by_stage) for field in fields}
            missing = [field for field in FEATURE_COLUMNS if measurements[field] is None]
            structure_metrics = {**prediction, **ipsae.get(candidate_id, {})}
            measurements.update({field: number(structure_metrics.get(field)) for field in STRUCTURE_COLUMNS})
            record.update(candidate_id=candidate_id, ranking_score=number(prediction.get("ranking_score")),
                          **measurements, missing_features=", ".join(missing),
                          status="partial measurements" if missing else "measured")
            row["metrics"] = {**prediction, **{name: value for name, value in measurements.items() if value is not None}}
            row.setdefault("raw_metadata", {})["benchmark_refold"] = record
            selected.append(row)
        report.append(record)
    return selected, pd.DataFrame(report, columns=REPORT_COLUMNS)


def publish(parent, rows, originals, target, *, owner_id, project_id, database=None, group_namespace=""):
    """Save scored structures using Studio's portable molecular coordinate store."""
    if not rows:
        return {"published": 0}
    from mn_molecular_design_studio import auth
    from mn_molecular_design_studio.molecular_database import MolecularDatabase

    user = next((entry for entry in auth.list_users()
                 if entry["id"] == owner_id and not entry.get("disabled")), None)
    if user is None and auth.is_development_mode() and auth.development_user()["id"] == owner_id:
        user = auth.development_user()
    if user is None:
        raise PermissionError("The pipeline owner no longer has an active Studio account.")
    auth.require_project_access(user, project_id)
    database = database if database is not None else MolecularDatabase()
    originals_by_id = {row["candidate_id"]: row["raw_metadata"] for row in originals}
    target_ids = {row["raw_metadata"]["benchmark_refold"]["benchmark_target_id"] for row in rows}
    name = "Benchmark refolds · " + ", ".join(sorted(target_ids))
    origin = {
        "type": "job", "collection_kind": "curated", "tool": "optimized_prediction_af3_cuda",
        "stage": "complex_refolding", "source_stage": "complex_refolding", "workflow_role": "independent_prediction",
        "workflow_id": "refolding.optimized_prediction", "benchmark_refold": True,
        "calculation_recorded": True, "prediction_engine": "optimized_prediction_af3_cuda",
        "run_id": parent.name, "task_group": parent.parent.name,
        "target_molecule_id": target.get("target_source_molecule_id"),
        "target_source_structure_id": target.get("target_source_structure_id"),
    }
    group_id = f"benchmark-refolds-{parent.name}"
    if group_namespace:
        group_id += f"-{group_namespace}"
    database.create_group(user, name, project_id=project_id, import_method="tool_output", origin=origin, group_id=group_id)
    published = 0
    for offset in range(0, len(rows), 32):
        batch = rows[offset:offset + 32]
        records = []
        for row in batch:
            detail = row["raw_metadata"]["benchmark_refold"]
            source_id = detail["source_molecule_id"]
            original = originals_by_id[source_id]
            structure = Path(row["complex_pdb"])
            records.append({
                "name": original["name"], "components": original.get("dataset_components", original["components"]),
                "metadata": detail,
                "source_key": f"{group_id}:{source_id}",
                "files": [{"name": structure.name, "content": structure.read_bytes(), "label": "AF3 CUDA · best refold",
                           "candidate_id": row["candidate_id"], "binder_chains": row["binder_chains"],
                           "target_chains": row["target_chains"], "database_structure_policy": "best_by_ranking_score"}],
            })
        result = database.import_records(user, records, group_id=group_id, import_method="tool_output", origin=origin)
        published += result["unique_count"]
        for row in batch:
            detail = row["raw_metadata"]["benchmark_refold"]
            source_id = detail["source_molecule_id"]
            context = {**origin, "candidate_id": row["candidate_id"], "is_representative": True,
                       "binder_chains": row["binder_chains"], "target_chains": row["target_chains"]}
            database.add_observation(group_id, source_id, "benchmark.af3_cuda", parent.name,
                                     {key: detail.get(key) for key in ("ranking_score", *FEATURE_COLUMNS, *STRUCTURE_COLUMNS)}, context=context,
                                     source_key=f"{group_id}:{source_id}:metrics")
    ensure_portable_structures(database, user, group_id)
    return {"published": published, "group_id": group_id}
