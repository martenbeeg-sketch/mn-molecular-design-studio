"""Join ligand evidence by compound, evaluating each receptor independently."""
from __future__ import annotations

from collections import defaultdict

PAIR = "Receptor pair"
PANEL = "Target panel"
REPORT = "Report poses"
AGREEMENT = "Engine agreement"
GEOMETRY = "Pass PoseBusters"
ANGLE = "Angle-supported side-chain H-bond"
REPORTED = "Reported side-chain H-bond"
NO_CONTACT_RULE = "No contact required"
REFERENCE_CONTACTS = {
    ANGLE: "target_side_chain_angle_supported_hydrogen_bond",
    REPORTED: "target_side_chain_hydrogen_bond",
    NO_CONTACT_RULE: None,
}
CONTACTS = {
    f"{action} {name}": (field, action == "Require")
    for action in ("Require", "Avoid")
    for name, field in (("H-bond", "target_residue_hydrogen_bond"),
                        ("side-chain H-bond", "target_side_chain_hydrogen_bond"),
                        (ANGLE.lower(), REFERENCE_CONTACTS[ANGLE]),
                        ("proximity", "target_residue_proximity_contact"))
}
CRITERIA = [REPORT, AGREEMENT, GEOMETRY, *CONTACTS]
MEASURES = {
    "pass": ("Criterion met", "0 or 1"),
    "engines": ("Engines with poses", "count"),
    "agreeing_engines": ("Agreeing engines", "count"),
    "closest_rmsd": ("Closest pose RMSD", "Å"),
    "posebusters_pass": ("Representative passes PoseBusters", "0 or 1"),
    "pharmit_fraction": ("Representative Pharmit match", "fraction"),
    "contact": ("Observed site contact", "0 or 1"),
}


def metrics_for(collections):
    for field, label, unit in (("panel_pass", "All target criteria met", "0 or 1"),
                               ("panel_evaluated_count", "Targets evaluated", "count"),
                               ("primary_posebusters_pass", "Reference pose passes PoseBusters", "0 or 1"),
                               ("primary_consensus_engine_count", "Agreeing reference engines", "count")):
        yield dict(field=field, label=label, unit=unit, method=PANEL)
    for data in collections:
        params = data["params"]
        for key, (label, unit) in MEASURES.items():
            if key == "contact" and params["criterion"] not in CONTACTS:
                continue
            yield dict(field=f"target_{params['panel_slot']}_{key}", label=f"{data['label']} · {label}",
                       unit=unit, method=PANEL)


def connected_engines(nodes, incoming, source):
    """Include wired engines even when they returned no candidates."""
    data = nodes[source]["data"]
    if data["kind"] == "tile_pose_redocking":
        yield data["params"]["workflow_parameters"].get("engine", "unidock_pro")
    elif data["kind"] == "ligand_pose_collection":
        for edge in incoming[source]:
            yield from connected_engines(nodes, incoming, edge["source"])


def validate_inputs(nodes, incoming, key):
    params = nodes[key]["data"]["params"]
    sources = [edge["source"] for edge in incoming[key]]
    if params["comparison_mode"] == PAIR:
        if len(sources) > 2:
            raise ValueError("Choose Target panel to compare more than two receptors.")
        for source in sources:
            if nodes[source]["data"]["kind"] != "ligand_pose_collection":
                continue
            parents = [nodes[edge["source"]]["data"] for edge in incoming[source]]
            settings = [p["params"]["workflow_parameters"] for p in parents if p["kind"] == "tile_pose_redocking"]
            sites = {(p.get("contact_residue"), p.get("contact_atom") or "") for p in settings if p.get("contact_residue")}
            if len(sites) > 1:
                raise ValueError(f"{nodes[source]['data']['label']} needs the same contact site for every engine.")
        return
    slots, reused = set(), set()
    for source in sources:
        data = nodes[source]["data"]
        if data["kind"] != "ligand_pose_collection":
            raise ValueError("Collect the engine poses separately for each target before comparing them.")
        slot = data["params"]["panel_slot"]
        if slot in slots:
            raise ValueError("Choose a distinct target number for each pose collection.")
        slots.add(slot)
        engines, sites = set(), set()
        saved = False
        for edge in incoming[source]:
            parent = nodes[edge["source"]]["data"]
            if parent["kind"] != "tile_pose_redocking":
                # Imported or nested collections carry their own measured engines.
                saved = True
                if parent["kind"] == "docked_pose_source":
                    settings = parent["params"]
                    reference = (settings.get("source_job"), settings.get("source_step"))
                    if all(reference):
                        if reference in reused:
                            raise ValueError("Choose a different saved pose collection for each target.")
                        reused.add(reference)
                continue
            settings = parent["params"]["workflow_parameters"]
            engines.add(settings.get("engine", "unidock_pro"))
            sites.add((settings.get("contact_residue", ""), settings.get("contact_atom", "")))
        criterion = data["params"]["criterion"]
        if criterion in CONTACTS and len(sites) > 1:
            raise ValueError(f"{data['label']} needs the same contact site for every engine.")
        if criterion == AGREEMENT and not saved and len(engines) < params["minimum_agreeing_engines"]:
            raise ValueError(f"Choose more distinct engines for {data['label']} or change its agreement criterion.")


def _evaluate(rows, expected, criterion, params):
    from .connected_ligand_screen import _pose_agreement

    models, closest, votes = _pose_agreement([r for r in rows if r["metrics"].get("pose_engine")], params)
    engines = {r["metrics"]["pose_engine"] for r, _ in models}
    measurements = {"engines": len(engines)}
    if not models:
        return measurements, None
    # When a required contact is observed, keep a pose showing it for review.
    # Never choose the representative by comparing scores from unlike engines.
    candidates = [row for row, _ in models]
    if criterion in CONTACTS:
        metric, required = CONTACTS[criterion]
        if required:
            candidates = [row for row in candidates if row["metrics"].get(metric) is True] or candidates
    representative = max(candidates, key=lambda row: (
        len(votes[row["candidate_id"]]), row["metrics"].get("posebusters_passed_all") is True,
        str(row["candidate_id"])))
    count = len(votes[representative["candidate_id"]])
    if closest is not None:
        measurements.update(closest_rmsd=closest, agreeing_engines=count)
    values = representative["metrics"]
    if isinstance(values.get("posebusters_passed_all"), bool):
        measurements["posebusters_pass"] = int(values["posebusters_passed_all"])
    if isinstance(values.get("pharmit_fraction_matched"), (int, float)):
        measurements["pharmit_fraction"] = values["pharmit_fraction_matched"]
    complete = expected == engines and len(rows) == len(models)
    if criterion == REPORT:
        measurements["pass"] = 1
    elif criterion == AGREEMENT:
        minimum = params["minimum_agreeing_engines"]
        measured = all(isinstance(row["metrics"].get("posebusters_passed_all"), bool) for row in rows)
        if count >= minimum or (complete and measured and len(engines) >= minimum and closest is not None):
            measurements["pass"] = int(count >= minimum)
    elif criterion == GEOMETRY:
        if "posebusters_pass" in measurements:
            measurements["pass"] = measurements["posebusters_pass"]
    else:
        metric, required = CONTACTS[criterion]
        observed = [row["metrics"].get(metric) for row, _ in models]
        # An absent measurement cannot be evidence of an absent contact.
        contact = any(value is True for value in observed)
        if contact or (complete and all(value is False for value in observed)):
            measurements["contact"] = int(contact)
            measurements["pass"] = int(contact == required)
    return measurements, representative


def _check_identity(compound, chemistry):
    if len(chemistry) > 1:
        from rdkit import Chem

        molecules = [Chem.MolFromSmiles(smiles) for smiles in chemistry]
        if None in molecules or len({Chem.MolToSmiles(mol) for mol in molecules}) != 1:
            raise ValueError(f"{compound} has conflicting recorded ligand chemistry across targets.")


def compare_panel(collections, params, *, expected_engines=None):
    """Collections are in reference-first order. Slot numbers survive canvas rewiring."""
    groups = []
    identities = defaultdict(set)
    for index, (data, rows) in enumerate(collections):
        by_compound = defaultdict(list)
        engines, sites = set(), set()
        if expected_engines:
            engines.update(expected_engines[index])
        for row in rows:
            raw, metrics = row["raw_metadata"], row["metrics"]
            compound = raw.get("compound_id")
            if not compound:
                raise ValueError("Every pose in a target comparison needs a compound ID.")
            if smiles := raw.get("ligand_smiles") or (raw.get("pose_geometry") or {}).get("smiles"):
                identities[compound].add(smiles)
            by_compound[compound].append(row)
            if engine := metrics.get("pose_engine"):
                engines.add(engine)
            if site := metrics.get("target_contact_residue"):
                sites.add((site, metrics.get("target_contact_atom") or ""))
        if data["params"]["criterion"] in CONTACTS and len(sites) > 1:
            raise ValueError(f"{data['label']} contains measurements for different contact sites.")
        groups.append((data, by_compound, engines))
    for compound in sorted(set().union(*(group.keys() for _, group, _ in groups))):
        _check_identity(compound, identities[compound])
        evidence = {}
        raw = {"compound_id": compound, "pose_evidence": evidence}
        metrics = {"panel_target_count": len(groups)}
        decisions = []
        for index, (data, group, engines) in enumerate(groups):
            criterion = data["params"]["criterion"]
            prefix = f"target_{data['params']['panel_slot']}"
            rows = group.get(compound, [])
            values, selected = _evaluate(rows, engines, criterion, params)
            metrics.update({f"{prefix}_{name}": value for name, value in values.items()})
            decisions.append(values.get("pass"))
            evidence[prefix] = [{"engine": r["metrics"].get("pose_engine"), "metrics": r["metrics"],
                                 "worker_structure": r["raw_metadata"].get("worker_structure"),
                                 "screening_input": r["raw_metadata"].get("screening_input")} for r in rows]
            metrics[prefix + "_name"] = data["label"]
            metrics[prefix + "_criterion"] = criterion
            if selected:
                metrics[prefix + "_engine"] = selected["metrics"]["pose_engine"]
                if index == 0:
                    source = selected["raw_metadata"]
                    raw.update(worker_structure=source.get("worker_structure"),
                               pose_file_digests=source.get("pose_file_digests"),
                               ligand_smiles=source.get("ligand_smiles") or source["pose_geometry"]["smiles"],
                               representative_engine=selected["metrics"]["pose_engine"])
                    if "agreeing_engines" in values:
                        metrics["primary_consensus_engine_count"] = values["agreeing_engines"]
                    if "posebusters_pass" in values:
                        metrics["primary_posebusters_pass"] = values["posebusters_pass"]
        metrics["panel_evaluated_count"] = sum(d is not None for d in decisions)
        if None not in decisions:
            metrics["panel_pass"] = int(all(decisions))
        yield {"candidate_id": compound, "source_tool": "ligand_pose_consensus", "stage": "analysis",
               "metrics": metrics, "raw_metadata": raw}
