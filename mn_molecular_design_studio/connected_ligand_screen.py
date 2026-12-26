"""Artifact handoffs for library screening and ligand-pose comparison."""
from __future__ import annotations

import copy
import math
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from mn_molecular_design_studio.cache_provenance import file_digest


def required_contact_inputs(graph):
    """Find settings needed by downstream filters, even after renaming or rewiring."""
    from .candidate_selection import selection_policy
    from .screening_panel import CONTACTS, PANEL, REFERENCE_CONTACTS

    nodes = {node["id"]: node for node in graph["nodes"]}
    incoming_edges = defaultdict(list)
    for edge in graph["edges"]:
        if edge["source"] in nodes:
            incoming_edges[edge["target"]].append(edge)

    def parents(key, kind, port=None, seen=frozenset()):
        if key in seen:
            return
        for edge in incoming_edges[key]:
            if port and edge.get("targetHandle") != port:
                continue
            source = edge["source"]
            if nodes[source]["data"]["kind"] == kind and nodes[source]["data"].get("enabled", True):
                yield source
            elif nodes[source]["data"]["kind"] in {"tanimoto_diversity", "interaction_similarity"}:
                yield from parents(source, kind, port="in", seen=seen | {key})

    required = set()
    for key, node in nodes.items():
        data = node["data"]
        if (data["kind"] == "ligand_pose_consensus" and data.get("enabled", True)
                and data["params"].get("comparison_mode") == PANEL):
            for collection in parents(key, "ligand_pose_collection"):
                if nodes[collection]["data"]["params"]["criterion"] in CONTACTS:
                    required.update(parents(collection, "tile_pose_redocking"))
        if (data["kind"] == "ligand_pose_consensus" and data.get("enabled", True)
                and data["params"].get("comparison_mode") != PANEL
                and REFERENCE_CONTACTS.get(data["params"].get("reference_contact"))):
            for collection in parents(key, "ligand_pose_collection", "alpha"):
                required.update(parents(collection, "tile_pose_redocking"))
        if data["kind"] != "filter" or not data.get("enabled", True):
            continue
        try:
            policy = selection_policy(data["params"])
        except ValueError:
            continue  # The filter editor reports invalid rules separately.
        fields = set(policy["required_metrics"])
        if policy["rule_logic"] == "all" or len(policy["rules"]) == 1:
            fields.update(rule["field"] for rule in policy["rules"])
        if "shortlist_target_direct_hbond_residues" in fields:
            for assessment in parents(key, "docked_pose_assess"):
                required.update(parents(assessment, "docked_pose_source"))
        if "target_hydrogen_bond_regions" in fields:
            required.update(parents(key, "tile_hybrid_pose_assessment"))
        for comparison in parents(key, "ligand_pose_consensus"):
            for metric, port in (("primary_side_chain_hbond", "alpha"), ("primary_angle_supported", "alpha"),
                                 ("counter_any_residue_hbond", "beta"), ("counter_any_proximity", "beta")):
                if metric in fields:
                    for collection in parents(comparison, "ligand_pose_collection", port):
                        required.update(parents(collection, "tile_pose_redocking"))
    return required


def screen_execution_plan(plan):
    """Schedule an authored screening loop once, with its normal external dependencies."""
    from mn_molecular_design_studio.pipeline_graph import SCREENING_STAGES

    graph = plan["graph"]
    internal = {node["id"] for node in graph["nodes"] if node["data"]["kind"] in SCREENING_STAGES}
    if not internal or len(internal) == len(graph["nodes"]):
        return None
    final = next(n["id"] for n in graph["nodes"] if n["data"]["kind"] == "active_results")
    wiring = [e for e in graph["edges"] if e["target"] in internal and e["source"] not in internal]
    # The feedback loop is executed by its existing controller. The outer
    # scheduler waits for both manifest inputs and dispatches the loop once.
    internal.remove(final)
    plan["incoming_edges"][final] = wiring
    plan["incoming"][final] = list(dict.fromkeys(e["source"] for e in wiring))
    plan["order"] = [node_id for node_id in plan["order"] if node_id not in internal]
    return final, internal


def active_recipe(graph, wiring, upstream):
    from mn_molecular_design_studio.pipeline_graph import SCREENING_STAGES

    selected = {n["id"]: copy.deepcopy(n) for n in graph["nodes"] if n["data"]["kind"] in SCREENING_STAGES}
    recipe = {**graph, "nodes": list(selected.values()), "template_id": "unidock_active_learning",
              "edges": [e for e in graph["edges"] if e["source"] in selected and e["target"] in selected]}
    recipe.pop("layout_groups", None)
    for edge, source in zip(wiring, upstream, strict=True):
        artifact = source.get("tile_artifact") or {}
        if not artifact.get("path") or not artifact.get("library_id"):
            raise ValueError("The connected chemical library manifest is unavailable or unregistered.")
        field = {"features": "feature_manifest", "centroids": "centroid_manifest"}[edge["targetHandle"]]
        selected[edge["target"]]["data"]["params"].update(library_id=artifact["library_id"],
                                                          **{field: artifact["path"]})
    return recipe


def run_screen(parent, current, graph, wiring, upstream, owner_id, project_id, persist):
    from mn_molecular_design_studio.collection_policy import collection_scope
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import (
        JobPaths, adopt_next_job_creation, create_job, read_json, submission_tags,
    )
    from mn_molecular_design_studio.engine.workflow_engine.workflows.active_learning_controller import (
        run_active_learning_pipeline,
    )

    recipe = active_recipe(graph, wiring, upstream)
    name = "Active-learning screen · " + graph["name"]
    if current.get("job_run_dir"):
        run_dir = Path(current["job_run_dir"])
        run_id = run_dir.name
    else:
        with collection_scope("none"), submission_tags(pipeline_parent_run_dir=str(parent),
                                                           studio_owner_id=owner_id,
                                                           studio_project_id=project_id):
            job = create_job("campaign", "visual_pipeline", "visual_pipeline", {}, {"pipeline_name": name})
        run_dir, run_id = job.run_dir, job.run_id
        current.update(job_run_dir=str(run_dir), status="running")
        persist()
    with adopt_next_job_creation(JobPaths("campaign", run_id, run_dir)):
        run_active_learning_pipeline(recipe, name, owner_id, project_id, gpu_device="none", publish_pose_receptor=True)
    result = read_json(run_dir / "result.json")
    if not result.get("success") or read_json(run_dir / "metadata.json").get("status") != "completed":
        raise RuntimeError("The connected active-learning screen did not complete.")
    if not result.get("metrics", {}).get("retained_pose_count"):
        raise ValueError("Set the screening loop to retain poses before connecting it to a pose filter.")
    return {"screening_run": f"campaign/{run_id}", "run_dir": str(run_dir)}, read_json(run_dir / "graph_execution.json")


def export_compounds(path, rows, *, owner_id, project_id):
    """Publish a bounded chemical selection, preserving the first ranked passing pose."""
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import utc_now
    from mn_molecular_design_studio.ligand_compounds import write_compound_set

    compounds = {}
    for row in rows:
        meta = row["raw_metadata"]
        compound = str(meta.get("compound_id") or "")
        smiles = str(meta.get("ligand_smiles") or "")
        if not compound or not smiles:
            raise ValueError("A passing pose is missing its compound ID or ligand chemistry.")
        if compound in compounds:
            if compounds[compound]["smiles"] != smiles:
                raise ValueError(f"{compound} has conflicting recorded ligand chemistry.")
            continue
        compounds[compound] = {
            "compound_id": compound, "compound_name": meta.get("compound_name") or compound, "smiles": smiles,
            "properties": {"selection_pose_id": row["candidate_id"]},
        }
    if not compounds:
        raise ValueError("The upstream filter passed no compounds.")
    payload = write_compound_set(path, name="Pipeline compound selection", compounds=list(compounds.values()),
        owner_id=owner_id, project_id=project_id, created_at=utc_now())
    return {"path": str(path), "sha256": file_digest(path), "compound_count": payload["compound_count"]}


def pose_evidence(ligand_sdf):
    """Return a heavy-atom graph with coordinates in the verified receptor frame."""
    from rdkit import Chem

    ligand = next(iter(Chem.SDMolSupplier(str(ligand_sdf), removeHs=True)), None)
    if ligand is None or ligand.GetNumConformers() != 1:
        return None
    smiles = Chem.MolToSmiles(ligand, canonical=False)
    # RDKit supplies the SMILES traversal of this molecule. Store the positions
    # in that order so symmetry matching can reconstruct the exact graph.
    import json
    order = json.loads(ligand.GetProp("_smilesAtomOutputOrder"))
    conformer = ligand.GetConformer()
    return {"smiles": smiles, "xyz": [[round(v, 3) for v in conformer.GetAtomPosition(index)] for index in order]}


def _rdkit_pose(receipt, original):
    """Match the submitted ligand, preserving specified stereochemistry and the receptor frame."""
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize

    mol = Chem.MolFromSmiles(receipt["smiles"])
    source = Chem.MolFromSmiles(original)
    if not mol or not source or not mol.GetNumAtoms() or len(receipt["xyz"]) != mol.GetNumAtoms():
        raise ValueError("Pose coordinates do not match the recorded chemical graph.")
    conformer = Chem.Conformer(mol.GetNumAtoms())
    conformer.Set3D(True)
    for i, position in enumerate(receipt["xyz"]):
        if len(position) != 3 or not all(math.isfinite(value) for value in position):
            raise ValueError("Invalid pose coordinates.")
        conformer.SetAtomPosition(i, position)
    mol.AddConformer(conformer, assignId=True)
    neutralize = rdMolStandardize.Uncharger()
    mol, source = neutralize.uncharge(mol), neutralize.uncharge(source)
    if (Chem.MolToSmiles(source, isomericSmiles=False) != Chem.MolToSmiles(mol, isomericSmiles=False)
            or not mol.HasSubstructMatch(source, useChirality=True)):
        raise ValueError("Pose chemistry differs from the submitted ligand.")
    return mol


def _agreement_groups(engines, neighbors):
    """Largest mutually agreeing set per pose. Edges only join distinct engines."""
    votes = defaultdict(set)

    def visit(group, remaining):
        if group:
            names = {engines[key] for key in group}
            for key in group:
                if len(names) > len(votes[key]):
                    votes[key] = names
        for index, key in enumerate(remaining):
            visit((*group, key), [other for other in remaining[index + 1:] if other in neighbors[key]])

    visit((), sorted(engines))
    return votes


def _pose_agreement(rows, params, *, contact=None):
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign

    models = []
    eligible = {}
    graphs = {}
    for row in rows:
        metadata, metrics = row["raw_metadata"], row["metrics"]
        if not (metadata.get("pose_geometry") and metadata.get("pose_reference_sha256")
                and metadata.get("ligand_smiles") and metrics.get("pose_engine")):
            continue
        try:
            mol = _rdkit_pose(metadata["pose_geometry"], metadata["ligand_smiles"])
        except (ValueError, KeyError, TypeError, RuntimeError, OverflowError):
            continue
        key = row["candidate_id"]
        models.append((row, mol))
        graphs[key] = Chem.MolToSmiles(mol)
        if metrics.get("posebusters_passed_all") is True and (not contact or metrics.get(contact) is True):
            eligible[key] = metrics["pose_engine"]
    neighbors = defaultdict(set)
    closest = None
    for (left, ligand_left), (right, ligand_right) in combinations(models, 2):
        a, b = left["candidate_id"], right["candidate_id"]
        if left["metrics"]["pose_engine"] == right["metrics"]["pose_engine"] or graphs[a] != graphs[b]:
            continue
        if left["raw_metadata"]["pose_reference_sha256"] != right["raw_metadata"]["pose_reference_sha256"]:
            continue
        try:
            rmsd = float(rdMolAlign.CalcRMS(ligand_left, ligand_right, maxMatches=10000))
        except RuntimeError:
            continue
        if not math.isfinite(rmsd):
            continue
        closest = rmsd if closest is None else min(closest, rmsd)
        if rmsd <= params["rmsd_cutoff"] and a in eligible and b in eligible:
            neighbors[a].add(b)
            neighbors[b].add(a)
    return models, closest, _agreement_groups(eligible, neighbors)


def _complete(rows, models, expected, fields):
    return (len(rows) == len(models) and expected == {r["metrics"]["pose_engine"] for r, _ in models}
            and len({r["raw_metadata"]["pose_reference_sha256"] for r, _ in models}) == 1
            and all(isinstance(r["metrics"].get(f), bool) for r, _ in models for f in fields if f))


def compare_poses(alpha_rows, beta_rows, params, *, expected_engines=None):
    """Build one row per compound and preserve unresolved compounds for review."""
    from . import screening_panel as panel

    contact = panel.REFERENCE_CONTACTS[params.get("reference_contact", panel.REPORTED)]
    minimum = params["minimum_agreeing_engines"]
    by_isoform = []
    identities = defaultdict(set)
    expected = [set(), set()]
    for index, rows in enumerate((alpha_rows, beta_rows)):
        groups = defaultdict(list)
        sites = set()
        if expected_engines:
            expected[index].update(expected_engines[index])
        for row in rows:
            raw, metrics = row["raw_metadata"], row["metrics"]
            compound = raw.get("compound_id")
            if not compound:
                raise ValueError("Every pose in a receptor comparison needs a compound ID.")
            groups[compound].append(row)
            if raw.get("ligand_smiles"):
                identities[compound].add(raw["ligand_smiles"])
            if engine := metrics.get("pose_engine"):
                expected[index].add(engine)
            if site := metrics.get("target_contact_residue"):
                sites.add((site, metrics.get("target_contact_atom") or ""))
        if len(sites) > 1:
            raise ValueError("Use the same contact site for every engine on a given receptor.")
        by_isoform.append(groups)
    primary_rows, counter_rows = by_isoform
    # A wired counter-screen may intentionally have fewer engines than the
    # reference vote. With saved evidence only, retain the minimum as a guard.
    counter_coverage = bool(expected_engines and expected_engines[1]) or len(expected[1]) >= minimum
    for compound in sorted(primary_rows.keys() | counter_rows.keys()):
        panel._check_identity(compound, identities[compound])
        alpha = primary_rows.get(compound, [])
        beta = counter_rows.get(compound, [])
        a_models, a_rmsd, a_votes = _pose_agreement(alpha, params, contact=contact)
        b_models, b_rmsd, b_votes = _pose_agreement(beta, params)
        selected = max(a_models, key=lambda rm: (
            len(a_votes[rm[0]["candidate_id"]]),
            rm[0]["metrics"].get("posebusters_passed_all") is True,
            rm[0]["metrics"].get("pharmit_fraction_matched") or 0.,
            str(rm[0]["candidate_id"]),
        ), default=(None, None))[0]
        record = {"candidate_id": compound, "source_tool": "ligand_pose_consensus", "stage": "analysis",
                  "metrics": {}, "raw_metadata": {"compound_id": compound}}
        metrics = record["metrics"]
        if a_rmsd is not None:
            metrics["primary_closest_pose_rmsd_angstrom"] = a_rmsd
        if b_rmsd is not None:
            metrics["counter_closest_pose_rmsd_angstrom"] = b_rmsd
        if selected:
            raw = selected["raw_metadata"]
            record["raw_metadata"].update(ligand_smiles=raw.get("ligand_smiles"), worker_structure=raw.get("worker_structure"),
                                          pose_file_digests=raw.get("pose_file_digests"),
                                          representative_engine=selected["metrics"].get("pose_engine"))
            if a_rmsd is not None:
                agreeing = a_votes[selected["candidate_id"]]
                if len(agreeing) >= minimum or _complete(alpha, a_models, expected[0], ("posebusters_passed_all", contact)):
                    metrics["primary_consensus_engine_count"] = len(agreeing)
                    metrics["primary_pose_consensus_pass"] = int(len(agreeing) >= minimum)
                    record["raw_metadata"]["agreeing_engines"] = sorted(agreeing)
            for source, field in (("target_side_chain_hydrogen_bond", "primary_side_chain_hbond"),
                                  (panel.REFERENCE_CONTACTS[panel.ANGLE], "primary_angle_supported"),
                                  ("posebusters_passed_all", "primary_posebusters_pass")):
                if isinstance(selected["metrics"].get(source), bool):
                    metrics[field] = int(selected["metrics"][source])
        metrics["counter_evaluated_engines"] = len({
            r["metrics"]["pose_engine"] for r, _ in b_models
            if isinstance(r["metrics"].get("target_residue_hydrogen_bond"), bool)})
        for source, field in (("target_residue_hydrogen_bond", "counter_any_residue_hbond"),
                              ("target_residue_proximity_contact", "counter_any_proximity")):
            if any(r["metrics"].get(source) is True for r, _ in b_models):
                metrics[field] = 1
            elif counter_coverage and _complete(beta, b_models, expected[1], (source,)):
                metrics[field] = 0
        counter = max(b_models, key=lambda rm: (
            len(b_votes[rm[0]["candidate_id"]]),
            rm[0]["metrics"].get("pharmit_fraction_matched") or 0.,
            str(rm[0]["candidate_id"]),
        ), default=(None, None))[0]
        if counter:
            record["raw_metadata"].update(counter_worker_structure=counter["raw_metadata"].get("worker_structure"),
                                          counter_representative_engine=counter["metrics"].get("pose_engine"))
        for label, representative in (("primary", selected), ("counter", counter)):
            if representative and "pharmit_fraction_matched" in representative["metrics"]:
                metrics[label + "_t3_pharmit_fraction"] = representative["metrics"]["pharmit_fraction_matched"]
        record["raw_metadata"]["pose_evidence"] = {
            label: [{"engine": r["metrics"].get("pose_engine"), "worker_structure": r["raw_metadata"].get("worker_structure"),
                     "metrics": {k: v for k, v in r["metrics"].items() if k.startswith(
                         ("target_", "pharmit_", "posebusters_", "rosetta_", "prediction_"))}}
                    for r in rows] for label, rows in (("primary", alpha), ("counter", beta))
        }
        yield record
