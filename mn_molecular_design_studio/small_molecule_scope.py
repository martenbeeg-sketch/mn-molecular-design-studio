"""Compound-first projections over approved screens and imported MN-Ligand docking runs."""
from __future__ import annotations

from collections import Counter, defaultdict
import hashlib
import json
import math
from statistics import median

from . import screening_index as screening

ENGINES = {"unidock_pro": "Uni-Dock Pro", "udp": "Uni-Dock Pro", "mol1": "Mol1",
           "alphafold3": "AlphaFold 3", "rosetta_ligand": "RosettaLigand",
           "vina": "Vina", "gnina": "GNINA"}
SCORES = {"best_score_kcal_mol": "kcal/mol", "estimated_dg_reu": "REU", "iptm": "ipTM"}
MEASURES = {"Interactions": "native_ligand_contact_residues", "H-bonds": "native_ligand_hydrogen_bond_residues",
            "Pharmit (%)": "pharmit_fraction_matched", "Interface (REU)": "rosetta_ligand_interface_reu"}
CHECKS = ("Interactions", "PoseBusters", "Pharmit (%)", "Interface (REU)")


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def number(value):
    if isinstance(value, bool):
        return None
    try:
        n = float(value)
        return n if math.isfinite(n) else None
    except (TypeError, ValueError, OverflowError):
        return None


def verdict(value):
    return {"true": "Pass", "false": "Fail", "0": "Fail", "1": "Pass",
            "0.0": "Fail", "1.0": "Pass"}.get(str(value).strip().lower())


def measures(details):
    values = {label: number(details.get(field)) for label, field in MEASURES.items()}
    if values["Pharmit (%)"] is not None:
        values["Pharmit (%)"] *= 100
    values["PoseBusters"] = verdict(details.get("posebusters_passed_all"))
    for field, unit in SCORES.items():
        score = number(details.get("prediction_" + field, details.get(field)))
        if score is not None:
            return {**values, "Score": score, "unit": unit}
    return {**values, "Score": number(details.get("shortlist_docking_score")),
            "unit": details.get("score_units") or ""}


def screen_rows(group):
    for item, info in group:
        with screening._open(item) as db:
            screening._check(db, item)
            for row in db.execute("SELECT compound, smiles, name, candidate, engine, status, details, json_extract(pose,'$.sha256') AS checksum FROM candidates"):
                details = json.loads(row["details"])
                yield dict(identity=(row["compound"], row["smiles"]), name=row["name"] or "",
                           candidate=row["candidate"], checksum=row["checksum"], run=item.run, engine=row["engine"], owner=item.owner, project=item.project,
                           target=info["target"] or item.title, status=row["status"], replicate=None,
                           preferred=False, shortlist=details.get("shortlist_status"),
                           issue=details.get("fastrelax_error") or details.get("qc_error"), **measures(details))


def earlier_flags(campaign, evidence):
    """Use only the original pose's explicit side-chain measurement, never transfer it to a new pose."""
    flags = defaultdict(dict)
    for item, info in screening.earlier_sources(campaign, evidence):
        rules = info.get("contacts") or []
        if len(rules) != 1 or not rules[0].get("residue"):
            continue
        rule = rules[0]
        with screening._open(item) as db:
            screening._check(db, item)
            for compound, smiles, raw in db.execute("SELECT compound,smiles,details FROM candidates"):
                details = json.loads(raw)
                result = verdict(details.get("target_side_chain_hydrogen_bond"))
                if result is None and rule.get("region") == "side_chain" and rule.get("mode") == "prefer":
                    if number(details.get("shortlist_preferred_contacts_evaluated")) == 1:
                        result = verdict(details.get("shortlist_preferred_contacts_matched"))
                if result:
                    key = "Earlier · " + rule["residue"] + " · " + item.run[:8]
                    flags[key].setdefault((compound, smiles), set()).add(result)
    return dict(flags)


def library_rows(database, user, filters, *, observation=None, observations=None):
    """Match the legacy docking admission in data_browser.saved_results. Never expose raw history."""
    if not database.path.is_file():
        return
    groups = database._visible_ids(user, collection="all", **filters)
    if not groups:
        return
    sql = """
        SELECT o.id,o.namespace,o.run_id,o.group_id,o.molecule_id,o.metrics,m.name,m.components,
               g.project_id,g.owner_id,s.id AS structure_id,
               json_extract(o.context,'$.row.compound_id') AS compound,
               json_extract(o.context,'$.target_label') AS target,
               json_extract(o.context,'$.target_structure_digest') AS receptor,
               coalesce(nullif(json_extract(o.context,'$.structure_digest'),''),
                        json_extract(s.context,'$.portable_sha256')) AS checksum,
               json_extract(o.context,'$.is_representative') AS preferred,
               json_extract(o.context,'$.row.replicate') AS replicate,
               json_extract(o.context,'$.campaign_evidence.count') AS saved_reports,
               json_extract(o.context,'$.campaign_evidence.checks') AS saved_checks,
               json_extract(o.context,'$.legacy_run_id') AS attempt,
               json_extract(o.context,'$.compound_form') AS form,
               json_extract(o.context,'$._replica_observation') AS original_id,
               json_extract(o.context,'$.status') AS status
        FROM molecule_observations o JOIN molecule_members m USING (group_id,molecule_id)
        JOIN molecule_groups g ON g.id=o.group_id
        LEFT JOIN molecule_structures s ON s.id=json_extract(o.context,'$.representation_id')
           AND s.molecule_id=o.molecule_id AND s.group_id=o.group_id
        WHERE o.group_id IN (SELECT value FROM json_each(?))
          AND o.run_id GLOB 'mnligand-*' AND json_extract(o.context,'$.task_group')='docking'
          AND coalesce(json_extract(o.context,'$.input_role'),'')=''
    """
    args = [json.dumps(groups)]
    if observation is not None:
        sql += " AND o.id=?"
        args.append(observation)
    if observations is not None:
        sql += " AND o.id IN (SELECT value FROM json_each(?))"
        args.append(json.dumps(observations))
    with database.connection() as db:
        for row in db.execute(sql, args):
            ligands = [c.get("smiles") for c in json.loads(row["components"]) if c.get("type") == "small_molecule"]
            if not row["compound"] or len(ligands) != 1 or not ligands[0]:
                continue
            project = row["project_id"] or ""
            cohort = (row["owner_id"], project, row["receptor"] or row["run_id"])
            form = json.loads(row["form"]) if row["form"] else None
            if form and (form.get("compound_id") != row["compound"] or form.get("attempt") != row["attempt"]
                         or not form.get("smiles")):
                continue
            smiles = form["smiles"] if form else ligands[0]
            checks = json.loads(row["saved_checks"] or "{}")
            yield dict(identity=(str(row["compound"]), smiles), name=row["name"] or "",
                       registered_smiles=ligands[0], compound_form=form,
                       cohort=cohort, candidate=row["id"], run=row["run_id"], engine=row["namespace"],
                       owner=row["owner_id"], project=project,
                       target=row["target"] or row["run_id"], status=row["status"] or "Unknown",
                       preferred=verdict(row["preferred"]) == "Pass", replicate=number(row["replicate"]),
                       group_id=row["group_id"], molecule_id=row["molecule_id"], original_id=row["original_id"] or row["id"],
                       structure_id=row["structure_id"], checksum=row["checksum"],
                       saved_reports=row["saved_reports"], attempt=row["attempt"],
                       saved_checks=checks, **measures({**checks, **json.loads(row["metrics"])}))


def by_compound(rows):
    result = defaultdict(lambda: defaultdict(list))
    for row in rows:
        result[row["identity"]][row["engine"], row["run"]].append(row)
    return {identity: dict(series) for identity, series in sorted(result.items())}


def representative(rows):
    if len(rows) == 1:
        return rows[0]
    preferred = [r for r in rows if r["preferred"]]
    return preferred[0] if len(preferred) == 1 else None


def value(rows, metric):
    preferred = representative(rows)
    if preferred:
        return preferred[metric]
    values = [r[metric] for r in rows if r[metric] is not None]
    if not values:
        return None
    if metric == "PoseBusters":
        return values[0] if len(set(values)) == 1 and len(rows) == len(values) else "Mixed"
    return median(values)


def project_rows(compounds, primary, other, *, query="", filters=(), subset=None):
    """One row per exact ID + SMILES. All current-pose filters must match the same pose."""
    result = {}
    totals = Counter(k[0] for k in compounds)
    positions = Counter()
    for identity, series in compounds.items():
        positions[identity[0]] += 1
        if subset is not None and identity not in subset:
            continue
        if query and not (query.casefold() in identity[0].casefold() or query in identity[1] or
                          any(query.casefold() in r["name"].casefold() for rows in series.values() for r in rows)):
            continue
        rows = series.get(primary, [])
        if filters and not any(all(matches(r, f) for f in filters) for r in rows):
            continue
        values = {m: value(rows, m) for m in ("Score", *MEASURES, "PoseBusters")}
        values["Poses"] = len(rows)
        if totals[identity[0]] > 1:
            values["Form"] = f"Form {positions[identity[0]]}/{totals[identity[0]]}"
        values["Review"] = ("Error" if any(r.get("issue") for r in rows) else
                            "Unresolved" if any(r.get("shortlist") == "unresolved" for r in rows) else None)
        if other:
            values["Compare"] = value(series.get(other, []), "Score")
        result[identity] = values
    return result


def matches(row, condition):
    if condition.startswith("Missing "):
        return row[condition[8:]] is None
    if condition == "Assessment error":
        return bool(row.get("issue"))
    if condition == "Has H-bonds":
        return (row["H-bonds"] or 0) > 0
    if condition == "Has contacts":
        return (row["Interactions"] or 0) > 0
    return row["PoseBusters"] == condition.removeprefix("PoseBusters ")


def ordered(rows, metric, descending):
    def order(key):
        v = rows[key][metric] if metric != "Compound" else key[0]
        return (v is not None if descending else v is None, v)
    return sorted(rows, key=order, reverse=descending)


def selection_keys(identities, saved):
    return {key for key in identities if digest(key) in saved}


def library_pose(database, user, selected):
    from .analysis_files import checksum
    from .data_browser import saved_receptor_file

    row = next(library_rows(database, user, {"scope": "all"}, observation=selected["candidate"]), None)
    if row != selected:
        raise PermissionError("The saved docking record has changed.")
    with database.connection() as db:
        observation = db.execute("SELECT metrics FROM molecule_observations WHERE id=? AND molecule_id=? AND group_id=?",
                                 (row["candidate"], row["molecule_id"], row["group_id"])).fetchone()
        if not observation:
            raise PermissionError("The saved measurement is no longer available.")
        structure = db.execute("SELECT * FROM molecule_structures WHERE id=? AND molecule_id=? AND group_id=?",
                               (row["structure_id"], row["molecule_id"], row["group_id"])).fetchone()
    metrics = json.loads(observation["metrics"])
    if not structure:
        return metrics, None, None
    structure = {**dict(structure), "context": json.loads(structure["context"])}
    path = database.structure_file(user, row["structure_id"])
    if row["checksum"] and checksum(path) != row["checksum"]:
        raise ValueError("This pose does not match the saved measurement.")
    receptor = None
    if path.suffix.lower() in {".pdbqt", ".sdf", ".mol"}:
        try:
            receptor = saved_receptor_file(database, user, structure)
        except (OSError, ValueError):
            pass
    return metrics, path, receptor
