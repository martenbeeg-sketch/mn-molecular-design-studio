"""Resolve saved docking poses and retain their score, chemistry and receptor lineage."""

from collections import defaultdict
import csv
import hashlib
import math
from pathlib import Path
import re
import tempfile

from mn_molecular_design_studio.evaluations import file_digest
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json

NAME = "Docked poses to MD shortlist"
TEMPLATE = "docked_pose_shortlist"
SHORTLIST_CSV = Path("artifacts/docked_pose_shortlist.csv")
CONTACT_METHODS = {
    "native_ligand_interactions": "Native Ligand Interactions", "plip": "PLIP", "pandamap": "PandaMap",
}
CONTACT_SITE_REGIONS = {"residue": "either", "side_chain": "side_chain", "backbone": "backbone"}
CONTACT_SITE_TYPES = {
    "contact": "proximity_contact",
    "hydrogen_bond": "hydrogen_bond",
    "angle_supported_hydrogen_bond": "angle_supported_hydrogen_bond",
}
CONTACT_METRICS = {
    "shortlist_target_contacts_passed", "shortlist_preferred_contacts_matched",
    "shortlist_preferred_contacts_evaluated", "shortlist_target_direct_hbond_residues",
    "target_contact_residue", "target_contact_atom", "target_hydrogen_bond_regions",
    *(f"target_{region}_{kind}" for region in CONTACT_SITE_REGIONS for kind in CONTACT_SITE_TYPES.values()),
}



def check_selection(selections, *, require_cutoffs=False):
    if not isinstance(selections, list) or len(selections) > 48:
        raise ValueError("Select up to 48 saved docking runs.")
    seen = set()
    for entry in selections:
        if not isinstance(entry, dict) or set(entry) != {"source_job", "field", "direction", "threshold"}:
            raise ValueError("Each docking input needs a saved run, score field, direction and cutoff.")
        if not re.fullmatch(r"[a-z0-9_-]+/[a-zA-Z0-9_-]+", str(entry["source_job"])) or entry["source_job"] in seen:
            raise ValueError("Select distinct managed docking runs.")
        seen.add(entry["source_job"])
        if not isinstance(entry["field"], str) or not entry["field"] or entry["direction"] not in {"lower", "higher"}:
            raise ValueError("Choose a recorded score field and cutoff direction for each docking run.")
        threshold = entry["threshold"]
        if threshold is None:
            if require_cutoffs:
                raise ValueError("Enter a score cutoff for each selected docking run.")
        elif type(threshold) not in {float, int} or not math.isfinite(threshold):
            raise ValueError("Docking cutoffs must be finite numbers.")
    if require_cutoffs and not seen:
        raise ValueError("Select at least one completed docking run.")


def source_info(source, user, project_id):
    from mn_molecular_design_studio.molecular_database_results import _authorized_run
    from mn_molecular_design_studio.runtime import runs_root

    if not re.fullmatch(r"[a-z0-9_-]+/[a-zA-Z0-9_-]+", str(source)):
        raise ValueError("Select a managed docking run.")
    root, _, _, _, recorded_project = _authorized_run(Path(runs_root()) / source, user)
    if project_id != recorded_project:
        raise PermissionError("Select a docking run from this project.")
    metadata = read_json(root / "metadata.json")
    if str(metadata.get("status", "")).lower() not in {"completed", "succeeded"}:
        raise ValueError("Select a completed docking run.")
    active = root / "artifacts/active_learning"
    archival = (active / "docking_scores.parquet").is_file()
    table = active / "docking_scores.parquet" if archival else root / "artifacts/docking_scores.csv"
    if not table.is_file() or not table.resolve().is_relative_to(root):
        raise ValueError("This run has no saved docking score table.")
    if archival:
        result = read_json(root / "result.json").get("metrics") or {}
        recipe = read_json(active / "source_campaign.json")
        graph = read_json(root / "graph_snapshot.json")
        node = next((node for item in graph.get("nodes", []) for node in [item.get("data", item)]
                     if node.get("kind") == "active_docking"), {})
        params = node.get("params") or {}
        fields = [str(result.get("score_field") or params.get("score_field") or "vina_score")]
        engine = str(recipe.get("engine") or params.get("engine") or metadata.get("tool") or "Docking")
        mode = recipe.get("docking_mode") or params.get("docking_mode") or ""
        receptor = active / "receptor.pdb"
        direction = "higher" if str(result.get("score_direction") or params.get("score_direction")).lower().startswith("higher") else "lower"
        units = str(result.get("score_units") or params.get("score_units") or recipe.get("score_units") or "")
    else:
        with table.open(encoding="utf-8-sig", newline="") as stream:
            header = stream.readline()
            stream.seek(0)
            sample = next(csv.DictReader(stream, delimiter="\t" if "\t" in header else ","), {})
        fields = [key for key, value in sample.items() if key and _is_score(key)
                  and score(value) is not None]
        if not fields:
            raise ValueError("No supported numeric docking scores were recorded in this job.")
        engine = str(sample.get("engine") or metadata.get("tool") or "Docking")
        mode = str(sample.get("protocol") or "")
        receptor = next((path for name in ("receptor.pdb", "target.pdb")
                         if (path := root / "artifacts/input" / name).is_file()), None)
        direction = "lower"
        units = ""
    if receptor is None or not receptor.is_file() or not receptor.resolve().is_relative_to(root):
        raise ValueError("This docking run has no accessible saved receptor.")
    return {"root": root, "table": table, "archival": archival, "receptor": receptor,
            "receptor_sha256": file_digest(receptor), "score_fields": fields, "engine": engine,
            "mode": mode, "direction": direction, "units": units}


def _is_score(key):
    key = key.casefold()
    return ("score" in key or "energy" in key or "affinity" in key or "delta" in key
            or key in {"vina", "ad4", "confidence"})


def score(value):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def passes(value, rule):
    return value is not None and (value <= rule["threshold"] if rule["direction"] == "lower" else value >= rule["threshold"])


def dataset_targets(user, project_id):
    from mn_molecular_design_studio import dataset_inventory, datasets
    from mn_molecular_design_studio.data_browser import ReadOnlyLibrary

    library = ReadOnlyLibrary()
    groups = datasets.catalog(library, user, project_id=project_id, source="imported")
    entries = dataset_inventory.structure_entries(library, groups)
    return library, {entry["structure_id"]: entry for entry in entries}


def prepare_sources(params, user, project_id):
    selections = params["docking_sources"]
    check_selection(selections, require_cutoffs=True)
    records = [(entry, source_info(entry["source_job"], user, project_id)) for entry in selections]
    chosen = params["target_source_structure_id"]
    library, entries = dataset_targets(user, project_id)
    digests = {record["receptor_sha256"] for _, record in records}
    if chosen:
        if chosen not in entries:
            raise ValueError("Select an accessible target from Datasets for this project.")
        # Freeze the selected representation and check against the actual file.
        digest = file_digest(library.structure_file(user, chosen))
        if digests != {digest}:
            raise ValueError("Selected poses and Dataset target must use the same prepared receptor. Choose the saved docking receptor or group these runs by receptor.")
    elif len(digests) != 1:
        raise ValueError("The selected jobs used different prepared receptors. Choose runs with the same receptor for one shortlist.")
    for entry, record in records:
        if entry["field"] not in record["score_fields"]:
            raise ValueError(f"{entry['field']} is unavailable in {entry['source_job']}. Choose a score recorded by this job.")
        if record["archival"] and entry["direction"] != record["direction"]:
            raise ValueError(f"The cutoff direction contradicts the saved scoring protocol for {entry['source_job']}.")
    return records


def collect(params, user, project_id):
    from mn_molecular_design_studio.cluster.config import artifact_uri, identity
    from mn_molecular_design_studio.engine.workflow_engine.workflows.quality_ligands import docking_candidates
    from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
    from mn_molecular_design_studio.target_residue_numbering_database import saved_target_residue_numbering

    records = prepare_sources(params, user, project_id)
    library = ReadOnlyLibrary()
    _, first = records[0]
    numbering = saved_target_residue_numbering(library, user, first["receptor_sha256"], output_project_id=project_id)
    rules = normalize_contact_rules(params["target_contacts"])
    pool, summary = [], []
    workstation = identity()
    for rule, record in records:
        limit = params["pose_limit_per_run"]
        if record["archival"]:
            candidates, unavailable = _archived_poses(rule, record, limit)
        else:
            candidates = [candidate for candidate in docking_candidates(record["root"], source_job_reference=rule["source_job"],
                          all_available=True) if passes(score(candidate["metrics"].get(rule["field"])), rule)]
            candidates.sort(key=lambda candidate: score(candidate["metrics"][rule["field"]]),
                            reverse=rule["direction"] == "higher")
            candidates, unavailable = candidates[:limit or None], 0
        for candidate in candidates:
            raw = candidate["raw_metadata"]
            raw["shortlist_pose_id"] = candidate["candidate_id"]
            raw["shortlist_docking_score"] = candidate["metrics"][rule["field"]]
            raw["shortlist_docking_source"] = rule["source_job"]
            pose = Path(candidate["complex_pdb"]).resolve()
            if pose.is_relative_to(record["root"]):
                group, run_id = rule["source_job"].split("/", 1)
                raw["docking_pose_locator"] = {
                    "workstation_id": workstation, "job_reference": rule["source_job"],
                    "artifact": artifact_uri(workstation, group, run_id, str(pose.relative_to(record["root"]))),
                    "sha256": raw.get("source_structure_digest") or file_digest(pose),
                }
            raw["shortlist_docking_protocol"] = {key: record[key] for key in ("engine", "mode", "units")}
            raw["pose_shortlist_contact_rules"] = rules
            if numbering:
                raw["target_residue_numbering"] = numbering
        summary.append({"source": rule["source_job"], "selected": len(candidates), "missing_pose": unavailable,
                        "score_field": rule["field"], "direction": rule["direction"], "threshold": rule["threshold"]})
        pool.extend(candidates)
    if not pool:
        raise ValueError("No saved pose passes the supplied docking cutoffs.")
    return pool, {"target_pdb": str(first["receptor"]), "receptor_sha256": first["receptor_sha256"]}, summary


def _archived_poses(rule, record, limit):
    import pyarrow.parquet as pq

    root, table, receptor = record["root"], record["table"], record["receptor"]
    retained = (table.parent / "retained_poses").resolve()
    candidates, missing = [], 0
    reader = pq.ParquetFile(table)
    required = {"score", "compound_id", "pose_path", "smiles"}
    if not required.issubset(reader.schema.names):
        raise ValueError("The retained score table lacks score or pose identities.")
    cols = list(required | ({"compound_name", "compound_key", "rank"} & set(reader.schema.names)))
    for batch in reader.iter_batches(batch_size=4096, columns=cols):
        for row in batch.to_pylist():
            if not passes(score(row["score"]), rule):
                continue
            if limit and len(candidates) >= limit:
                return candidates, missing
            if not row["pose_path"]:
                missing += 1
                continue
            path = (root / row["pose_path"]).resolve()
            if not path.is_relative_to(retained) or not path.is_file():
                missing += 1
                continue
            pose_digest = file_digest(path)
            identifier = hashlib.sha256(f"{rule['source_job']}:{row['compound_id']}:{pose_digest}".encode()).hexdigest()[:32]
            candidates.append({"candidate_id": identifier, "source_tool": record["engine"], "stage": "analysis",
                "target_pdb": str(receptor), "complex_pdb": str(path),
                "metrics": {rule["field"]: float(row["score"])}, "raw_metadata": {
                    "source_job_reference": rule["source_job"], "source_structure_digest": pose_digest,
                    "pose_id": identifier, "artifact_kind": "protein_ligand_pose",
                    "compound_id": row["compound_id"], "compound_name": row.get("compound_name") or row["compound_id"],
                    "ligand_smiles": row["smiles"], "target_structure_digest": record["receptor_sha256"],
                    "components": [{"type": "small_molecule", "role": "ligand", "smiles": row["smiles"]}],
                }})
    return candidates, missing


CONTACT_REGIONS = {"either": "Either", "side_chain": "Side chain", "backbone": "Backbone"}
CONTACT_MODES = {"prefer": "Prefer", "require": "Require", "avoid": "Avoid"}
CONTACT_TYPES = {
    "": "Any reported interaction",
    "contact": "Heavy-atom proximity (≤4.5 Å, Native)",
    "hydrogen_bond": "Reported direct hydrogen bond",
    "angle_supported_hydrogen_bond": "Angle-supported hydrogen bond (Native)",
    "water_bridge": "Water bridge", "salt_bridge": "Salt bridge", "halogen_bond": "Halogen bond",
    "hydrophobic": "Hydrophobic contact", "pi": "π interaction",
}


def normalize_contact_rules(rules):
    """Keep old atom-specific rules as hard requirements."""
    if not isinstance(rules, list):
        raise ValueError("Target contact rules must be a list.")
    checked = []
    for rule in rules:
        if not isinstance(rule, dict) or set(rule) - {"residue", "atom", "interaction", "region", "mode"}:
            raise ValueError("Each contact rule describes an author residue, region and preference.")
        legacy = "region" not in rule and "mode" not in rule and bool(rule.get("atom")) and bool(rule.get("interaction"))
        values = {
            "residue": str(rule.get("residue") or "").strip().upper(),
            "region": str(rule.get("region") or "either"),
            "mode": str(rule.get("mode") or ("require" if legacy else "prefer")),
            "atom": str(rule.get("atom") or "").strip().upper(),
            "interaction": str(rule.get("interaction") or ""),
        }
        if (not re.fullmatch(r"[^:\s]+:-?\d+[A-Za-z]?:[A-Za-z0-9]+", values["residue"])
                or values["region"] not in CONTACT_REGIONS or values["mode"] not in CONTACT_MODES
                or values["interaction"] not in CONTACT_TYPES
                or values["atom"] and not re.fullmatch(r"[A-Za-z0-9]+", values["atom"])):
            raise ValueError("Use an author residue such as A:277:SER and choose how to match it.")
        # Chain and insertion-code identifiers are case-sensitive.
        chain, index, residue = str(rule["residue"]).strip().split(":")
        values["residue"] = f"{chain}:{index}:{residue.upper()}"
        if values not in checked:
            checked.append(values)
    return checked


def contact_metrics(rules, residue_labels, contact_rows, *, method="native_ligand_interactions"):
    """Evaluate contact rules and retain the evidence for the selected site."""
    from mn_molecular_design_studio.ligand_pose_contacts import protein_atom_region

    rules = normalize_contact_rules(rules)
    known = set(residue_labels.values())
    contacts = defaultdict(list)
    for row in contact_rows:
        atom = row["protein_atom"].upper()
        region = row.get("protein_region") or protein_atom_region(atom)
        evidence = str(row.get("evidence") or "").lower().replace("_", " ")
        contacts[row["author_residue"]].append((atom, region, row["interaction"], evidence))

    def region_and_atom(rule, atom, region):
        expected = {"side_chain": "SC", "backbone": "BB"}.get(rule["region"])
        if (expected and region in {"SC", "BB"} and region != expected) or (rule["atom"] and atom and rule["atom"] != atom):
            return False
        if (expected and region not in {"SC", "BB"}) or (rule["atom"] and not atom):
            return None
        return True

    def matches(rule, interaction):
        if rule["residue"] not in known:
            return None
        if method != "native_ligand_interactions" and interaction in {"contact", "angle_supported_hydrogen_bond"}:
            # PLIP and PandaMap report selected interaction classes. A
            # missing report from them cannot certify 4.5 Å clearance or
            # establish whether the Native angle criterion was satisfied.
            return None
        outcomes = []
        for residue in (rule["residue"], ""):
            for atom, region, kind, evidence in contacts[residue]:
                if interaction == "angle_supported_hydrogen_bond":
                    if kind != "hydrogen_bond":
                        continue
                    if evidence and evidence != "bonded hydrogen":
                        continue
                elif interaction and kind != interaction:
                    continue
                outcome = region_and_atom(rule, atom, region)
                if outcome is True and (not residue or interaction == "angle_supported_hydrogen_bond" and not evidence):
                    outcome = None
                outcomes.append(outcome)
        if True in outcomes:
            return True
        return None if None in outcomes else False

    hard_pass, prefer = [], []
    direct = set()
    uncertain = set()
    for rule in rules:
        matched = matches(rule, rule["interaction"])
        bond = matches(rule, "hydrogen_bond")
        if bond is True:
            direct.add(rule["residue"])
        elif bond is None:
            uncertain.add(rule["residue"])
        if rule["mode"] == "prefer":
            prefer.append(matched)
        elif rule["mode"] == "avoid":
            hard_pass.append(None if matched is None else not matched)
        else:
            hard_pass.append(matched)
    metrics = {"shortlist_preferred_contacts_matched": sum(value is True for value in prefer),
               "shortlist_preferred_contacts_evaluated": sum(value is not None for value in prefer)}
    if not uncertain - direct:
        metrics["shortlist_target_direct_hbond_residues"] = len(direct)
    evaluated_sites = {(rule["residue"], rule["atom"]) for rule in rules}
    if len(evaluated_sites) == 1:
        residue, selected_atom = evaluated_sites.pop()
        metrics["target_contact_residue"] = residue
        if selected_atom:
            metrics["target_contact_atom"] = selected_atom
        for region_name, region in CONTACT_SITE_REGIONS.items():
            site = {"residue": residue, "atom": selected_atom, "region": region}
            for interaction, metric in CONTACT_SITE_TYPES.items():
                state = matches(site, interaction)
                if state is not None:
                    metrics[f"target_{region_name}_{metric}"] = state
        hb_regions = [metrics.get(f"target_{region}_hydrogen_bond") for region in ("side_chain", "backbone")]
        if None not in hb_regions:
            metrics["target_hydrogen_bond_regions"] = sum(hb_regions)
    if False in hard_pass:
        metrics["shortlist_target_contacts_passed"] = False
    elif None not in hard_pass:
        metrics["shortlist_target_contacts_passed"] = True
    return metrics


def rank(analysis_rows, limit, contact_method="native_ligand_interactions"):
    """Join measurements by exact input pose and keep incomplete evidence visible."""
    grouped = defaultdict(dict)
    for branch, rows in analysis_rows:
        for row in rows:
            identifier = row.get("raw_metadata", {}).get("shortlist_pose_id")
            if identifier:
                if branch in grouped[identifier]:
                    raise ValueError(f"Duplicate {branch} evidence for one docking pose.")
                grouped[identifier][branch] = row
    ranking = []
    for identifier, branch in grouped.items():
        anchor = branch.get("rosetta_fastrelax")
        if not anchor:
            continue
        measurements = {key: row.get("metrics", {}) for key, row in branch.items()}
        merged = {**anchor, "metrics": {key: value for key, value in anchor["metrics"].items()
                                       if key not in CONTACT_METRICS}}
        for method, values in measurements.items():
            merged["metrics"].update({key: value for key, value in values.items()
                                      if key not in {"qc_status", "qc_error", "analysis_status"}
                                      and (key not in CONTACT_METRICS or method == contact_method)})
        merged["metrics"]["shortlist_contact_method"] = CONTACT_METHODS[contact_method]
        metrics = merged["metrics"]
        pose_valid = metrics.get("posebusters_passed_all")
        contact = metrics.get("shortlist_target_contacts_passed")
        status = ("eligible" if pose_valid in (True, 1) and contact in (None, True, 1)
                  else "failed" if pose_valid in (False, 0) or contact in (False, 0) else "unresolved")
        required = any(rule.get("mode", "require") in {"require", "avoid"}
                       for rule in anchor["raw_metadata"].get("pose_shortlist_contact_rules", []))
        if required and contact is None and status == "eligible":
            status = "unresolved"
        metrics["shortlist_status"] = status
        merged["raw_metadata"] = {**anchor["raw_metadata"], "shortlist_analysis": measurements}
        merged["raw_metadata"].pop("native_interaction_profile", None)
        native = branch.get("native_ligand_interactions", {}).get("raw_metadata", {})
        if "native_interaction_profile" in native:
            merged["raw_metadata"]["native_interaction_profile"] = native["native_interaction_profile"]
        ranking.append(merged)
    return rank_evidence(ranking, limit)


def rank_evidence(ranking, limit):
    """Rank merged evidence across every batch without loading structures."""
    def key(row):
        metrics = row["metrics"]
        fraction = metrics.get("pharmit_fraction_matched")
        energy = metrics.get("rosetta_ligand_interface_reu")
        return ({"eligible": 0, "unresolved": 1, "failed": 2}[metrics["shortlist_status"]],
                -metrics.get("shortlist_preferred_contacts_matched", 0),
                -fraction if isinstance(fraction, (int, float)) else 0,
                energy if isinstance(energy, (int, float)) else math.inf,
                row["candidate_id"])
    ranking.sort(key=key)
    for index, row in enumerate(ranking, 1):
        row["metrics"]["shortlist_rank"] = index
        row["metrics"]["shortlist_selected"] = row["metrics"]["shortlist_status"] == "eligible" and index <= limit
    return ranking


def assessment_tools(settings):
    tools = ["rosetta_fastrelax", "posebusters", "native_ligand_interactions"]
    if settings.get("run_plip", True):
        tools.append("plip")
    if settings.get("run_pandamap", True):
        tools.append("pandamap")
    if settings.get("pharmacophore_query"):
        tools.append("pharmit_pose_match")
    return tools


def assessment_table(rows):
    for row in rows:
        raw = row["raw_metadata"]
        paired = {key: raw[key] for key in ("representative_engine", "counter_representative_engine", "counter_worker_structure") if key in raw}
        method_evidence = {
            f"{method}_{key}": value
            for method, metrics in raw.get("shortlist_analysis", {}).items()
            if method in CONTACT_METHODS
            for key, value in metrics.items()
            if key in CONTACT_METRICS
        }
        yield {"candidate_id": row["candidate_id"], "compound_id": raw.get("compound_id"),
               "worker_structure": raw.get("worker_structure"), **paired,
               **{f"docking_{key}": value for key, value in raw.get("docking_pose_locator", {}).items()},
               **row["metrics"], **method_evidence}


def write_shortlist_csv(run_dir, rows):
    """Publish the complete ranked table before graph finalization begins."""
    import pandas as pd

    path = Path(run_dir) / SHORTLIST_CSV
    with tempfile.TemporaryDirectory(dir=path.parent, prefix=".shortlist-") as directory:
        temporary = Path(directory) / path.name
        pd.DataFrame(assessment_table(rows)).to_csv(temporary, index=False)
        temporary.replace(path)
