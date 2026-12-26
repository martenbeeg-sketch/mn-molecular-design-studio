"""Execute a saved visual graph through the normal scheduler job adapters."""
from __future__ import annotations

import copy
import hashlib
import inspect
import json
import re
import shutil
import signal
import subprocess
import tempfile
import time
import secrets
from pathlib import Path
from typing import Any

from mn_molecular_design_studio.pipeline_graph import (
    NODE_CATALOG, OPTIMIZED_PREDICTION_NODE_ENGINES, RFD4_DESIGN_NODES, RFD4_FOLDING_NODES, RFD4_ORIGINAL_DESIGN_NODES, fingerprint,
    RF3_MOLECULE_NAMES, RF3_MOLECULE_ONLY, rfd4_node_options, scope_root, validate_graph,
)
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import create_job, finish_job, read_json, update_status, utc_now, write_json
from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
from mn_molecular_design_studio.mimosa_motif import hydrate_candidate_fixed_motif
from mn_molecular_design_studio import pipeline_tile_workflows


def file_digest(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _path(value, run_dir=None) -> Path:
    path = resolve_stored_path(value, run_dir=run_dir, must_exist=True)
    if path is None:
        raise ValueError(f"Pipeline input is unavailable: {value}")
    return path


def _handoff_files(*sources):
    """Detect replacement or edits without reading entire collections on every poll."""
    stamps = []
    for source in sources:
        for field in ("candidates_jsonl", "review_candidates_jsonl", "candidate_set_manifest"):
            if path := source.get(field):
                stat = Path(path).stat()
                stamps.append((field, str(path), stat.st_dev, stat.st_ino, stat.st_size,
                               stat.st_mtime_ns, stat.st_ctime_ns))
    return stamps


def _prepare_handoff(active, parent, node_id, key, source):
    """Keep the validated input to this running step separate from completed job reuse."""
    from mn_molecular_design_studio import candidate_sets

    previous = active.get(node_id)
    if previous and previous[0] == key:
        _, files, adapted = previous
        try:
            if files == _handoff_files(source, adapted):
                return adapted
        except FileNotFoundError:
            # A removed intermediate can be rebuilt from the original collection.
            pass
    adapted = candidate_sets.chaperone_handoff(parent, node_id, source)
    if adapted is not None:
        active[node_id] = (key, _handoff_files(source, adapted), adapted)
    return adapted


def _checkpoint_digest(state):
    """Compare progress without serializing every pose path from completed inputs."""
    progress = {**state, "nodes": {}}
    progress.pop("updated_at", None)
    for node_id, step in state["nodes"].items():
        output = step.get("output") or {}
        # complete() freezes this file inventory and fingerprints the output.
        # Keep all mutable batch, transfer and recovery receipts in the comparison.
        if output.get("fingerprint") and output.get("content_manifest"):
            step = {**step, "output": {k: v for k, v in output.items() if k != "content_manifest"}}
        progress["nodes"][node_id] = step
    return hashlib.sha256(json.dumps(progress, separators=(",", ":")).encode()).digest()


def _absolute_candidates(source: dict) -> list[dict]:
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import read_candidates
    from mn_molecular_design_studio.cofolding_results import enrich_candidate, uses_refold_evidence
    from mn_molecular_design_studio.target_residue_numbering import map_candidate_target
    run_dir = _path(source["run_dir"])
    rows = copy.deepcopy(read_candidates(_path(source["candidates_jsonl"], run_dir)))
    for row in rows:
        for key in ("target_pdb", "complex_pdb", "binder_pdb"):
            if row.get(key):
                resolved = resolve_stored_path(row[key], run_dir=run_dir)
                if resolved:
                    row[key] = str(resolved)
    target = source.get("target") or {}
    return [map_candidate_target(
        enrich_candidate(run_dir, row, include_interface_pae=False) if uses_refold_evidence(row) else row, target)
        for row in rows]


def _selected_source_rows(kind: str, selected: list[dict], all_rows: list[dict]) -> list[dict]:
    """Keep source-loader annotations when materializing a pipeline input node.

    ``project_design_source`` enriches selected rows with verified MIMOSA
    fixed-residue identities. Re-reading the normalized candidate file is
    still useful for source kinds that only select rows, but must not replace
    those enriched project-design rows with their unhydrated originals.
    """
    if kind == "project_design_source":
        return copy.deepcopy(selected)
    selected_ids = {str(candidate.get("candidate_id") or "") for candidate in selected}
    return [candidate for candidate in all_rows
            if str(candidate.get("candidate_id") or "") in selected_ids]


def _local_source(parent: Path, node_id: str, candidates: list[dict], target: dict | None = None, analysis_runs: list[dict] | None = None, *, final_evidence=False) -> dict:
    """Write a new candidate collection, keeping upstream artifacts read-only."""
    destination = parent / "artifacts" / "pipeline_nodes" / node_id
    normalized = destination / "artifacts" / "normalized_candidates"
    normalized.mkdir(parents=True, exist_ok=True)
    candidate_path = normalized / "candidates.jsonl"
    candidate_path.write_text("".join(json.dumps(c) + "\n" for c in candidates))
    if final_evidence:
        import pandas as pd
        from mn_molecular_design_studio.output_vocabulary import evidence_rows
        pd.DataFrame(evidence_rows(candidates)).to_csv(normalized / "final_evidence.csv", index=False)
    write_json(destination / "metadata.json", {"status": "completed", "tool": "pipeline_collection", "run_id": node_id})
    write_json(destination / "input.json", {"inputs": {}, "params": {}})
    write_json(destination / "result.json", {"success": True, "outputs": {"candidates": candidates}})
    return {"run_dir": str(destination), "candidates_jsonl": str(candidate_path), "target": target or {}, "candidate_count": len(candidates), "analysis_runs": analysis_runs or []}


def source_designs(source_run_dir: str, project_id: str, selected_ids=None) -> tuple[Path, list[dict]]:
    from mn_molecular_design_studio.design_validation import design_candidates
    run_dir = _path(source_run_dir)
    marker = read_json(run_dir / "molecular_design_studio.json")
    if str(marker.get("project_id") or "") != project_id:
        raise ValueError("The selected design job must belong to this project.")
    candidates = design_candidates(run_dir)
    if selected_ids is not None:
        wanted = set(selected_ids)
        if not wanted.issubset({str(c.get("candidate_id")) for c in candidates}):
            raise ValueError("Only filter-passing designs from the selected successful job can be used.")
        candidates = [c for c in candidates if str(c.get("candidate_id")) in wanted]
    if not candidates:
        raise ValueError("This job has no successful, filter-passing designs.")
    return run_dir, candidates


def _candidate_sources_with_target_identity(sources):
    """Derive the target identity for saved collections without changing receipts."""
    from mn_molecular_design_studio import candidate_sets

    result = []
    for branch, source in sources:
        target = source.get("target") or {}
        if target and not target.get("identity"):
            target = copy.deepcopy(target)
            target["identity"] = candidate_sets.target_identity(target)
            source = {**source, "target": target}
        result.append((branch, source))
    return result


def source_generations(source_run_dir: str, project_id: str, selected_ids=None, *, stage=None) -> tuple[Path, list[dict]]:
    from mn_molecular_design_studio.generation_io import generated_candidates
    run_dir=_path(source_run_dir)
    if str(read_json(run_dir/'molecular_design_studio.json').get('project_id') or '')!=project_id:
        raise ValueError('The selected generator job must belong to this project.')
    candidates=generated_candidates(run_dir,stage=stage)
    if selected_ids is not None:
        wanted=set(selected_ids)
        if not wanted.issubset({c['candidate_id'] for c in candidates}):
            raise ValueError('Select generated designs from the completed generator job.')
        candidates=[c for c in candidates if c['candidate_id'] in wanted]
    if not candidates:raise ValueError('This job has no completed generation outputs.')
    return run_dir,candidates


def source_project_designs(source_run_dir: str, project_id: str, selected_ids=None, *, include_complex_results=False) -> tuple[Path, list[dict]]:
    """Load structure-bearing candidates from any completed design job in this project."""
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import read_candidates

    run_dir = _path(source_run_dir)
    marker = read_json(run_dir / "molecular_design_studio.json")
    metadata = read_json(run_dir / "metadata.json")
    result = read_json(run_dir / "result.json")
    if str(marker.get("project_id") or "") != str(project_id):
        raise ValueError("The selected design job must belong to this project.")
    if (not include_complex_results and metadata.get("task_group") != "design") or metadata.get("status") not in {"completed", "succeeded"} or result.get("success") is not True:
        raise ValueError("Choose a completed design job with successful outputs.")

    rows = []
    for candidate in read_candidates(run_dir / "artifacts/normalized_candidates/candidates.jsonl"):
        if not include_complex_results and candidate.get("stage") not in {"generation.backbone", "generation.backbone_sequence", "sequence_design", "complex_refolding"}:
            continue
        if not include_complex_results and not candidate.get("binder_chains"):
            continue
        if include_complex_results and not (candidate.get("complex_pdb") and candidate.get("target_chains")):
            continue
        structure = candidate.get("complex_pdb") or candidate.get("binder_pdb")
        if not structure:
            continue
        resolved = resolve_stored_path(structure, run_dir=run_dir, must_exist=True)
        if resolved is None or not resolved.is_file():
            continue
        row = copy.deepcopy(candidate)
        for key in ("target_pdb", "complex_pdb", "binder_pdb"):
            if row.get(key):
                path = resolve_stored_path(row[key], run_dir=run_dir, must_exist=True)
                if path:
                    row[key] = str(path)
        row = hydrate_candidate_fixed_motif(row, run_dir)
        rows.append(row)

    if selected_ids is not None:
        wanted = {str(value) for value in selected_ids}
        available = {str(row.get("candidate_id") or "") for row in rows}
        if not wanted or not wanted.issubset(available):
            raise ValueError("Select one or more structure-bearing candidates from this completed design job.")
        rows = [row for row in rows if str(row.get("candidate_id") or "") in wanted]
    if not rows:
        raise ValueError("This completed job has no structure-bearing design candidates.")
    return run_dir, rows


def source_molecule_selection(source_run_dir: str, project_id: str, selected_ids=None):
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import read_candidates
    run_dir = _path(source_run_dir)
    marker = read_json(run_dir / "molecular_design_studio.json")
    metadata = read_json(run_dir / "metadata.json")
    snapshot = read_json(run_dir / "selection_snapshot.json")
    if (marker.get("project_id") != project_id or snapshot.get("project_id") != project_id
            or metadata.get("tool") != "database_selection" or metadata.get("status") != "completed"):
        raise ValueError("Use a completed Database selection snapshot from this project.")
    candidates = read_candidates(run_dir)
    expected = set(snapshot.get("molecule_ids") or [])
    if not expected or {row["candidate_id"] for row in candidates} != expected:
        raise ValueError("The Database selection snapshot is incomplete.")
    if selected_ids is not None:
        if not set(selected_ids).issubset(expected):
            raise ValueError("Selected molecules are not present in this frozen selection.")
        candidates = [row for row in candidates if row["candidate_id"] in selected_ids]
    return run_dir, candidates


def _generation_target(params, source=None):
    target=copy.deepcopy((source or {}).get('target') or {})
    own_input=bool(params.get('target_pdb'))
    target.update({k:v for k,v in params.items() if k in {'target_pdb','target_chains','hotspots','pipeline_task','ligand','motif_atom_spec'} and (own_input or v not in ('',None,[]))})
    if params.get('ligand_residue'):
        target['ligand_original_code']=params['ligand_residue']['name']
    chains=target.get('target_chains',[])
    if isinstance(chains,str):chains=[c for c in re.split(r'[,;\s]+',chains) if c]
    target['target_chains']=chains
    return target


def _sequence_only_target(target: dict) -> bool:
    from mn_molecular_design_studio.target_identity import is_sequence_carrier_reference

    return (target.get("target_type") in {"fasta_idr", "idr", "sequence"} or bool(target.get("target_fasta"))
            or is_sequence_carrier_reference(target.get("target_pdb") or ""))


def _optimized_prediction_tasks(engine: str, source: dict, params: dict) -> list[dict]:
    """Convert connected candidate complexes into shared prediction tasks."""
    import io
    from Bio.PDB import MMCIFIO, PDBIO, Select
    from mn_molecular_design_studio import design_validation
    from mn_molecular_design_studio.structure_templates import connected_reference_templates, match_reference_templates
    from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES

    profile = ENGINE_PROFILES[engine]
    if engine == "localfold":
        from mn_molecular_design_studio import localfold
        profile = localfold.profile_for(profile, str(params.get("model", "alphafold3")))
    direct_input = source.get("molecule_task")
    predict_affinity = engine == "boltz2" and params.get("predict_affinity", False)
    if predict_affinity and (not isinstance(direct_input, dict) or direct_input.get("task_type") != "protein_ligand"):
        raise ValueError("Connect Molecular inputs set to Protein–ligand complex for Boltz-2 affinity.")
    if isinstance(direct_input, dict):
        task_input = copy.deepcopy(direct_input)
        from mn_molecular_design_studio.batching import MAX_PREDICTION_ITEMS, prediction_collection_tasks
        from mn_molecular_design_studio.pipeline_molecule_inputs import target_sequence_records

        targets = target_sequence_records(task_input)
        partners = task_input.get("partner_sequence_records") or []
        if targets and profile.get("input_kind") == "boltzgen":
            raise ValueError("BoltzGen Fold uses a fixed target structure. Connect a collection to Partner sequences.")
        if targets or partners:
            from itertools import product

            template = {key: value for key, value in task_input.items()
                        if key not in {"sequence_file", "target_sequence_records", "partner_sequence_records"}}
            if max(1, len(targets)) * max(1, len(partners)) > MAX_PREDICTION_ITEMS:
                raise ValueError(f"{profile['label']} accepts up to {MAX_PREDICTION_ITEMS} predictions per step.")
            tasks = []
            for target, partner in product(targets or [{}], partners or [{}]):
                values = dict(template)
                if target:
                    values["target_protein_sequences"] = target["protein_sequences"]
                if partner:
                    values["partner_protein_sequences"] = partner["protein_sequences"]
                if task_input.get("cyclic_partner") and ":" in values["partner_protein_sequences"]:
                    raise ValueError("Each macrocyclic prediction accepts one cyclic partner chain.")
                label = "_".join(row["name"] for row in (target, partner) if row)
                for item in _optimized_prediction_tasks(engine, {**source, "molecule_task": values}, params):
                    item["name"] = label if item["name"] == "cofold_task" else f"{label}_{item['name']}"
                    tasks.append(item)
                if len(tasks) > MAX_PREDICTION_ITEMS:
                    raise ValueError(f"{profile['label']} accepts up to {MAX_PREDICTION_ITEMS} predictions per step.")
            return tasks
        task_type = str(task_input.get("task_type") or "")
        target_sequences = str(task_input.get("target_protein_sequences") or "")
        partner_sequences = str(task_input.get("partner_protein_sequences") or "")
        target_pdb = str(task_input.get("target_pdb") or "").strip()
        if _sequence_only_target(task_input):
            target_pdb = ""
        target_chain = str(task_input.get("target_chain_id") or "A").strip()
        wired_template = source.get("target") or {}
        if wired_template.get("target_pdb") and params.get("use_target_template", True) and not _sequence_only_target(wired_template):
            target_pdb = wired_template["target_pdb"]
            chains = wired_template.get("target_chains") or []
            target_chain = chains if isinstance(chains, str) else ",".join(chains)
        if profile.get("input_kind") == "boltzgen":
            if not target_pdb or not partner_sequences:
                raise ValueError("BoltzGen Fold needs a target PDB path and a protein partner sequence.")
            if re.search(r"[:\n\r]", partner_sequences):
                raise ValueError("BoltzGen Fold accepts one protein partner sequence per task.")
            if len(target_chain) != 1 or target_chain.upper() == "Z":
                raise ValueError("BoltzGen Fold requires a one-character target chain ID other than Z.")
            target_path = _path(target_pdb)
            if target_path.suffix.lower() in {".cif", ".mmcif"}:
                from Bio.PDB import MMCIFParser
                structure = MMCIFParser(QUIET=True).get_structure("boltzgen-target", str(target_path))
            else:
                from Bio.PDB import PDBParser
                structure = PDBParser(QUIET=True).get_structure("boltzgen-target", str(target_path))
            model = next(structure.get_models())
            if target_chain not in model:
                raise ValueError(f"BoltzGen Fold cannot find target chain {target_chain!r} in {target_path.name}.")

            class TargetChain(Select):
                def accept_chain(self, candidate_chain):
                    return candidate_chain.id == target_chain

            stream = io.StringIO()
            writer = PDBIO()
            writer.set_structure(structure)
            writer.save(stream, TargetChain())
            return [{
                "name": "cofold_task", "target_pdb_text": stream.getvalue(),
                "target_chain_id": target_chain, "binder_sequence": partner_sequences,
            }]

        if task_type == "protein":
            task = {"name": "cofold_task", "protein_sequences": target_sequences}
            protein_count = len([part for part in re.split(r"[:\n\r]+", target_sequences) if part.strip()])
            target_chain_ids = list("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"[:protein_count])
        elif task_type in {"protein_protein", "protein_macrocyclic"}:
            task = {
                "name": "cofold_task", "target_protein_sequences": target_sequences,
                "binder_sequence": partner_sequences,
            }
            target_count = len([part for part in re.split(r"[:\n\r]+", target_sequences) if part.strip()])
            partner_count = len([part for part in re.split(r"[:\n\r]+", partner_sequences) if part.strip()])
            chain_ids = list("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz")
            target_chain_ids = chain_ids[:target_count]
            partner_chain_ids = chain_ids[target_count:target_count + partner_count]
        else:
            task = {"name": "cofold_task", "protein_sequences": target_sequences}
            protein_count = len([part for part in re.split(r"[:\n\r]+", target_sequences) if part.strip()])
            target_chain_ids = list("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"[:protein_count])

        for molecule_key in ("dna_sequences", "rna_sequences", "ligand_ccd_codes", "ligand_smiles"):
            task[molecule_key] = str(task_input.get(molecule_key) or "")
        if task_type == "protein_ligand" and task_input.get("compound_name"):
            task["compound_name"] = str(task_input["compound_name"]).strip()
        if profile.get("supports_msa"):
            task["molecule_chain_options"] = [
                {"id": chain_id, "use_msa": bool(params.get("target_use_msa", params.get("use_target_msa", True)))}
                for chain_id in target_chain_ids
            ]
            if task_type in {"protein_protein", "protein_macrocyclic"}:
                task["molecule_chain_options"].extend(
                    {"id": chain_id, "use_msa": False}
                    for chain_id in partner_chain_ids
                )
        if task_type == "protein_macrocyclic" and task_input.get("cyclic_partner"):
            partner_chain = partner_chain_ids[0]
            partner_option = next((option for option in task.setdefault("molecule_chain_options", [])
                                   if option.get("id") == partner_chain), None)
            if partner_option is None:
                partner_option = {"id": partner_chain, "use_msa": False}
                task["molecule_chain_options"].append(partner_option)
            partner_option["cyclic"] = True

        if target_pdb and profile.get("supports_templates") and params.get("use_target_template", True):
            target_path = _path(target_pdb)
            if target_path.suffix.lower() in {".cif", ".mmcif"}:
                from Bio.PDB import MMCIFParser
                structure = MMCIFParser(QUIET=True).get_structure("cofold-template", str(target_path))
            else:
                from Bio.PDB import PDBParser
                structure = PDBParser(QUIET=True).get_structure("cofold-template", str(target_path))
            model = next(structure.get_models())
            selected_chains = [part.strip() for part in re.split(r"[,;\s]+", target_chain) if part.strip()]
            templates = []
            for index, chain_id in enumerate(selected_chains):
                if chain_id not in model:
                    raise ValueError(f"Could not find target chain {chain_id!r} in {target_path.name}.")

                class TargetChain(Select):
                    def accept_chain(self, candidate_chain):
                        return candidate_chain.id == chain_id

                stream = io.StringIO()
                writer = MMCIFIO()
                writer.set_structure(structure)
                writer.save(stream, TargetChain())
                query_ids = list("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz")
                if index >= len(target_chain_ids):
                    raise ValueError("The target structure contains more chains than the target protein sequences entered.")
                templates.append({
                    "name": f"target_{query_ids[index]}.cif", "text": stream.getvalue(),
                    "query_chain_id": query_ids[index], "template_chain_id": chain_id,
                })
            task["structure_templates"] = templates
        tasks = prediction_collection_tasks(task, compound_set_file=task_input.get("compound_set_file"))
        if predict_affinity:
            from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import (
                _assign_molecule_chain_ids, _parse_ligands, _parse_proteins,
            )

            for item in tasks:
                codes, smiles = _parse_ligands(item["ligand_ccd_codes"], item["ligand_smiles"])
                if len(codes) + len(smiles) != 1 or item["dna_sequences"].strip() or item["rna_sequences"].strip():
                    raise ValueError("Boltz-2 affinity needs a protein target and one small molecule per prediction.")
                if not item.get("compound_name"):
                    raise ValueError("Enter a compound name for the ligand in Molecular inputs.")
                _, _, _, ccd_entities, smiles_entities = _assign_molecule_chain_ids(
                    _parse_proteins(item["protein_sequences"]), [], [], codes, smiles, task_index=1,
                )
                item["affinity_binder"] = (ccd_entities or smiles_entities)[0]["id"]
        return tasks

    rows = _absolute_candidates(source)
    if not rows:
        raise ValueError(f"{profile['label']} needs at least one connected candidate complex.")
    if source.get("prediction_task_preview"):
        rows = rows[:1]
    from mn_molecular_design_studio.batching import MAX_PREDICTION_ITEMS
    if len(rows) > MAX_PREDICTION_ITEMS:
        raise ValueError(f"{profile['label']} accepts up to {MAX_PREDICTION_ITEMS} candidate complexes per pipeline step; reduce the upstream selection.")
    if engine == "boltz2" and source.get("target", {}).get("pipeline_task") in {"ligand_binder", "motif_ligand"}:
        tasks = []
        for candidate in rows:
            code = (candidate.get("raw_metadata") or {}).get("ligand_original_code", "")
            if not re.fullmatch(r"[A-Z0-9]{1,5}", code):
                raise ValueError("Boltz-2 needs a CCD or SMILES ligand definition. This motif uses a custom ligand fragment; connect RosettaFold3 to preserve its input atom graph.")
            if not candidate.get("binder_sequence"):
                raise ValueError("The generated design has no binder sequence.")
            task = {"name": candidate["candidate_id"], "binder_sequence": candidate["binder_sequence"],
                    "ligand_ccd_codes": code, "compound_id": code, "compound_name": code,
                    "molecule_chain_options": [{"id": "A", "use_msa": False}],
                    "source_candidate_id": candidate["candidate_id"]}
            if source.get("run_dir"):
                task["source_run_dir"] = str(_path(source["run_dir"]))
            tasks.append(task)
        return tasks
    run_dir = _path(source["run_dir"])
    tasks = []
    chain_ids = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
    target = source.get("target") or {}
    sequence_only = _sequence_only_target(target)
    requires_structure = profile["api_engine"] == "boltzgen_fold_opt_msa"
    use_template = not sequence_only and profile.get("supports_templates") and (
        requires_structure or params.get("use_target_template", True))
    reference_templates = connected_reference_templates(target) if use_template else {}
    if requires_structure and sequence_only:
        raise ValueError("BoltzGen Fold requires target coordinates and cannot use a sequence-only target.")
    for candidate in rows:
        candidate_id = str(candidate.get("candidate_id") or "")
        if not candidate_id:
            raise ValueError(f"{profile['label']} cannot map a candidate without an ID back to its input.")
        library = candidate.get("raw_metadata") or {}
        if library.get("studio_molecule_id") and library.get("components") and not requires_structure:
            from mn_molecular_design_studio.scientific_contracts import component_prediction_task
            task = component_prediction_task(
                candidate, run_dir, target_use_msa=bool(params.get("target_use_msa", True)),
            )
            if reference_templates:
                contract = task["scientific_contract"]
                chain_map = contract["chain_map"]
                target_ids = set(contract["target_protein_ids"])
                task["structure_templates"] = match_reference_templates(reference_templates, {
                    row["chain"]: row["sequence"] for row in contract["components"]
                    if chain_map[row["chain"]] in target_ids
                }, chain_map)
            tasks.append(task)
            continue
        info = design_validation.candidate_description(run_dir, candidate)
        if candidate.get("source_tool") in {"bindcraft2_generator", "boltzgen_generator", "esmfold2_binder_design"}:
            observed = ":".join(design_validation.sequence(info["chains"][chain]) for chain in info["binder_chains"])
            if observed.replace(":", "") != str(candidate.get("binder_sequence") or "").replace(":", ""):
                raise ValueError("Generator binder sequence differs from structure; cannot predict a mismatched VHH.")
        target_chains = list(info["target_chains"])
        binder_chains = list(info["binder_chains"])
        if not target_chains and (requires_structure or set(binder_chains) != set(info["chains"])):
            raise ValueError(f"Candidate {candidate_id} has no identified target chain for {profile['label']} cofolding.")
        ordered = [*target_chains, *binder_chains]
        if len(ordered) > len(chain_ids):
            raise ValueError(f"Candidate {candidate_id} exceeds {profile['label']}'s protein-chain limit.")
        chain_map = {chain: chain_ids[index] for index, chain in enumerate(ordered)}
        if requires_structure:
            if len(target_chains) != 1:
                raise ValueError("BoltzGen Fold needs exactly one target chain; select a single target chain before connecting this node.")
            target_chain = target_chains[0]
            if reference_templates:
                matched = match_reference_templates(
                    reference_templates, {target_chain: design_validation.sequence(info["chains"][target_chain])}, chain_map,
                )[0]
                target_chain = matched["template_chain_id"]
                structure_path = _path(target["target_pdb"])
            else:
                structure_path = info["structure_path"]
            if len(target_chain) != 1 or target_chain.upper() == "Z":
                raise ValueError("BoltzGen Fold requires a one-character target chain ID other than Z.")
            structure = design_validation.read_structure(structure_path)
            class TargetChain(Select):
                def accept_chain(self, candidate_chain):
                    return candidate_chain.id == target_chain
            stream = io.StringIO()
            writer = PDBIO()
            writer.set_structure(structure)
            writer.save(stream, TargetChain())
            tasks.append({
                "name": candidate_id,
                "target_pdb_text": stream.getvalue(),
                "target_chain_id": target_chain,
                "binder_sequence": info["binder_sequence"],
                "source_candidate_id": candidate_id,
                "source_run_dir": str(run_dir),
            })
            continue

        task = {
            "name": candidate_id,
            "target_protein_sequences": ":".join(design_validation.sequence(info["chains"][chain]) for chain in target_chains),
            "binder_sequence": info["binder_sequence"],
            "molecule_chain_options": [
                {"id": chain_map[chain], "use_msa": bool(profile.get("supports_msa") and params.get("target_use_msa", True) and chain in target_chains)}
                for chain in ordered
            ],
            "source_candidate_id": candidate_id,
            "source_run_dir": str(run_dir),
        }
        if reference_templates and target_chains:
            task["structure_templates"] = match_reference_templates(reference_templates, {
                chain: design_validation.sequence(info["chains"][chain]) for chain in target_chains
            }, chain_map)
        elif use_template and target_chains:
            structure = design_validation.read_structure(info["structure_path"])
            templates = []
            for chain in target_chains:
                class TargetChain(Select):
                    def accept_chain(self, candidate_chain):
                        return candidate_chain.id == chain
                stream = io.StringIO()
                writer = MMCIFIO()
                writer.set_structure(structure)
                writer.save(stream, TargetChain())
                templates.append({
                    "name": f"target_{chain_map[chain]}.cif",
                    "text": stream.getvalue(),
                    "query_chain_id": chain_map[chain],
                    "template_chain_id": chain,
                })
            task["structure_templates"] = templates
        tasks.append(task)
    return tasks


def _optimized_prediction_request(engine: str, params: dict, source: dict, name: str) -> dict:
    """Build a shared prediction request for a direct molecule task or design candidates."""
    from mn_molecular_design_studio.engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES
    from mn_molecular_design_studio.prediction_configuration import prediction_sample_defaults

    if engine == "boltz2":
        from mn_molecular_design_studio.prediction_configuration import boltz_settings
        params = boltz_settings(params)
    profile = ENGINE_PROFILES[engine]
    if engine == "localfold":
        from mn_molecular_design_studio import localfold
        profile = localfold.profile_for(profile, str(params.get("model", "alphafold3")))
    option_keys = {setting["key"] for setting in profile.get("settings", ())}
    engine_options = {
        setting["key"]: params[setting["key"]]
        for setting in profile.get("settings", ())
        if setting["key"] in params and setting["key"] not in {"use_msa", "use_msa_server"}
    }
    if engine == "boltz2":
        engine_options["write_full_pae"] = True
        engine_options["use_msa_server"] = bool(params.get("target_use_msa", True))
    msa_setting = "target_use_msa" if "target_use_msa" in params else "use_target_msa"
    if "use_msa" in option_keys:
        engine_options["use_msa"] = bool(params.get(msa_setting, True))
    ligand_only = engine == "boltz2" and source.get("target", {}).get("pipeline_task") in {"ligand_binder", "motif_ligand"}
    if ligand_only:
        engine_options.update(use_msa=False, use_msa_server=False)
    if engine == "alphafold3":
        engine_options["model"] = params.get("model", "alphafold3")
    terms_accepted = bool(params.get("accept_alphafold3_terms", False))
    return {
        "schema_version": 1,
        "workflow": "refolding.optimized_prediction",
        "parameters": {
            "engine": engine,
            "optimization_mode": params.get("optimization_mode", "off"),
            "job_name": name,
            "seed": int(params.get("seed", 0)),
            "samples": int(params.get("samples", prediction_sample_defaults(profile)[0])),
            "num_recycles": int(params.get("num_recycles", profile.get("default_recycles", 10))),
            "cpu_cores": int(params.get("cpu_cores", 4)),
            **({"source_run_dir": source["run_dir"], "candidates_jsonl": source["candidates_jsonl"],
                "validation_mode": "complex", "validation_require_passing": bool(source.get("require_native_passing"))}
               if source.get("deferred_run_source") else {"tasks": _optimized_prediction_tasks(engine, source, params)}),
            "engine_options": engine_options,
            "use_target_template": bool(params.get("use_target_template", profile.get("requires_target_template", False))),
            "target_use_msa": False if ligand_only else bool(params.get(msa_setting, True)),
            "accept_alphafold3_terms": terms_accepted,
        },
    }


def filter_candidates(rows: list[dict], settings: dict) -> list[dict]:
    from mn_molecular_design_studio.candidate_selection import evaluate_selection, selected_candidates
    outcomes = evaluate_selection(rows, settings)
    if outcomes and all(row["raw_metadata"]["selection"]["status"] == "not_evaluated" for row in outcomes):
        return outcomes[:settings["limit"]] if settings.get("limit") else outcomes
    return selected_candidates(outcomes)


def node_request(kind: str, params: dict, source: dict, name: str) -> dict:
    """Turn a registered graph node into a workflow request."""
    if source.get("run_sources"):
        from mn_molecular_design_studio.run_graph import source_request, deferred_source
        return source_request(kind, params, deferred_source(source["run_sources"][0], source), name)
    if kind in pipeline_tile_workflows.TILES:
        inputs = {"candidates": source} if source.get("deferred_run_source") else source.get("workflow_inputs", {})
        return pipeline_tile_workflows.workflow_request(
            pipeline_tile_workflows.TILES[kind], params["workflow_parameters"], inputs, name,
            design_mode=params.get("ligand_design_mode", ""),
        )
    if kind in OPTIMIZED_PREDICTION_NODE_ENGINES and (kind == "prediction_af3_cuda" or source.get("deferred_run_source")):
        return _optimized_prediction_request(OPTIMIZED_PREDICTION_NODE_ENGINES[kind], params, source, name)
    workflow = NODE_CATALOG[kind]["workflow"]
    p = copy.deepcopy(params)
    if kind == "pharmit_pose_match":
        p.pop("skip_without_query", None)
    if kind == "docked_pose_assess":
        from mn_molecular_design_studio.docked_pose_shortlist import assessment_tools

        p["pharmacophore_query"] = p.get("pharmacophore_query") or None
        if p["contact_rule_method"] not in assessment_tools(p):
            raise ValueError("Enable the interaction method selected for contact filtering.")
        p["cpu_cores"] = 4
    if kind == "md_analysis":
        from mn_molecular_design_studio.md_pipeline import recorded_ligand_resname, validate_analysis_parameters
        if not source.get("md_source"):
            raise ValueError("Connect an exact Saved MD run before MD Analysis.")
        parameters = {**validate_analysis_parameters(p), **source["md_source"]}
        if not p.get("ligand_selection", "").strip() and (name := recorded_ligand_resname(source.get("source_metadata"))):
            parameters["ligand_resname_hint"] = name
        return {"schema_version": 1, "workflow": workflow, "parameters": parameters}
    if kind == "af2" and source.get("target", {}).get("pipeline_task") in {"ligand_binder", "motif_ligand"}:
        raise ValueError("AlphaFold2 does not predict ligand complexes. Use RosettaFold3, or ESMFold for the binder alone.")
    if kind in {"peptide_trap", "kejia_idr"}:
        from mn_molecular_design_studio.binder_pipeline import sequence_template_parameters

        p = sequence_template_parameters(p, source.get("target") or {})
        if kind == "kejia_idr":
            p["template_structure"] = str(_path(p["template_structure"])) if p.get("template_structure") else None
        p["job_name"] = name
        return {"schema_version": 1, "workflow": workflow, "parameters": p}
    if kind == "boltz2":
        # Historical saved graphs retain target MSA by default. New recipes may
        # explicitly select single-sequence conditioning; binder chains retain
        # their per-chain policy through _optimized_prediction_tasks.
        p.setdefault("target_use_msa", True)
    if kind in RFD4_DESIGN_NODES or kind in RFD4_FOLDING_NODES:
        from mn_molecular_design_studio import design_validation
        target=source.get("target") or {}
        p["target_structure"]=target.get("target_pdb") or p.get("target_structure") or None
        p["job_name"]=name
        if kind in RFD4_FOLDING_NODES:
            from mn_molecular_design_studio.rfd4_proteina_input import folding_sampling_overrides

            sampling = folding_sampling_overrides(p.pop("sampling_options", {}), cuda=kind == "rfd4_fold_cuda")
            if sampling:
                p["options"] = sampling
            if target.get("target_pdb"):
                p["protein_sequences"] = ""
            if source.get("structure_paths"):
                p.update(input_files=source["structure_paths"], target_structure=None, protein_sequences="")
            if source.get("molecule_task"):
                task=source["molecule_task"]
                if any(task.get(key) for key in ("sequence_file", "target_sequence_records", "partner_sequence_records")):
                    raise ValueError("RFD4's direct sequence mode accepts one complex. Connect a structure or candidate collection for a batch.")
                if any(task.get(k) for k in ("dna_sequences","rna_sequences","ligand_smiles","ligand_ccd_codes")):
                    raise ValueError("The RFD4 protein folding node accepts protein sequences; use the design tool for RNA or molecule-conditioned tasks.")
                p["protein_sequences"]=":".join(str(task.get(k) or "").strip() for k in ("target_protein_sequences","partner_protein_sequences") if task.get(k))
                p["target_structure"] = None
            if source.get("candidates_jsonl"):
                rows=_absolute_candidates(source)
                p["input_files"]=[str(design_validation.candidate_description(_path(source["run_dir"]),row)["structure_path"]) for row in rows]
                parents = [{key: row.get(key) for key in ('candidate_id', 'target_chains', 'binder_chains', 'complex_pdb', 'target_pdb')}
                           for row in rows]
                if kind == "rfd4_fold_cuda":
                    p.setdefault("options", {})["source_candidates_by_input"] = parents
                else:
                    p.setdefault("options", {})["source_candidates"] = dict(zip(
                        (Path(path).name for path in p["input_files"]), parents, strict=True))
                p["target_structure"]=None
                p["protein_sequences"] = ""
        else:
            p["options"] = rfd4_node_options(kind, p.pop("options_json", "{}"))
            p["input_files"]=[x.strip() for x in str(p.get("input_files") or "").splitlines() if x.strip()]
            chains=target.get("target_chains") or []
            p["target_chains"]=[x for x in re.split(r"[,;\s]+",chains) if x] if isinstance(chains,str) else chains
            p["hotspots"]=target.get("hotspots","")
            if p["task"] in {"unconditional", "rna_design"}:
                p.update(target_structure=None, target_chains=[], hotspots="")
            if (p["task"] != "cyclic_peptide_binder" and (p["input_mode"] == "annotated_cif" or p["task"] == "score_structures")
                    and not p["input_files"] and target.get("target_pdb")):
                p["input_files"] = [target["target_pdb"]]
            if kind in RFD4_ORIGINAL_DESIGN_NODES and p["task"] != "protein_binder":
                p.update(avoid_structures=[], also_bind_structures=[])
            if p.get("task") in {"antibody", "tcr"} and p.get("input_mode") == "guided":
                design_chains = p["options"].get("design_chains") or []
                if not design_chains or not p["options"].get("cdr_residues"):
                    raise ValueError("Select the framework chains and CDR residues in the RFD4 design step.")
                if set(design_chains).intersection(p["target_chains"]):
                    raise ValueError("Select different target and framework chains for RFD4.")
            if target.get("target_sequence"):
                from mn_molecular_design_studio.rfd4_proteina_input import idr_binder_condition_spec, parse_idr_fasta
                from mn_molecular_design_studio.target_identity import is_sequence_carrier_reference

                p["target_structure"] = target.get("target_pdb")
                if p.get("task") != "protein_binder" or not is_sequence_carrier_reference(p["target_structure"]):
                    raise ValueError("An IDR sequence input requires RFD4 protein-binder design and a staged sequence.")
                if p["target_chains"] != ["A"] or p["input_files"]:
                    raise ValueError("An IDR sequence input uses a single staged chain A.")
                target_sequence = parse_idr_fasta(target["target_sequence"])
                carrier = design_validation.protein_chains(design_validation.read_structure(_path(p["target_structure"])))
                if set(carrier) != {"A"} or design_validation.sequence(carrier["A"]) != target_sequence:
                    raise ValueError("The staged target does not match the recorded IDR sequence. Apply the Target step again.")
                p.update(input_mode="condition_spec", condition_spec=idr_binder_condition_spec(
                    target_sequence, target_filename=Path(p["target_structure"]).name,
                    binder_length_min=p["length_min"], binder_length_max=p["length_max"], hotspots=p["hotspots"]))
            if p.get("input_mode") == "condition_spec" and p.get("target_structure"):
                from mn_molecular_design_studio.rfd4_proteina_input import rebind_condition_spec_target
                p["condition_spec"] = rebind_condition_spec_target(
                    p.get("condition_spec", ""), Path(p["target_structure"]).name, p["input_files"],
                )
            campaign=p.pop("distributed_campaign",None)
            if campaign is not None:
                if p.get("task")!="protein_binder" or p.get("input_mode") not in {"guided","guided_binder","condition_spec"} or p["input_files"]:
                    raise ValueError("RFD4 distributed campaigns support one guided or condition-spec protein-binder target only.")
                campaign={**campaign,"generator_id":"rfd4_proteina"}
                campaign.setdefault("seed",int(p.get("seed") or 0))
                from mn_molecular_design_studio.engine.workflow_engine.workflows.distributed_campaign import validate_campaign_config
                p["distributed_campaign"]=validate_campaign_config(campaign)
        return {"schema_version":1,"workflow":workflow,"parameters":p}
    if isinstance(source.get("molecule_task"), dict):
        molecule_task = source["molecule_task"]
        if kind == "af2":
            from mn_molecular_design_studio.prediction_configuration import af2_input_settings

            p = af2_input_settings(p, molecular_input=True)
            if p.get("use_binder_template") or p.get("use_interface_template"):
                raise ValueError("Target-only evaluation cannot use binder or interface templates.")
            if p.get("af2_validation_mode") == "conditioned_self_consistency":
                raise ValueError("Conditioned self-consistency requires a designed complex. Choose target_only for a target plus binder sequence.")
            target_pdb = str(molecule_task.get("target_pdb") or "").strip()
            partner_sequence = str(molecule_task.get("partner_protein_sequences") or "").strip()
            partner_records = molecule_task.get("partner_sequence_records") or []
            if molecule_task.get("target_sequence_records") or molecule_task.get("sequence_file"):
                raise ValueError("AlphaFold2 uses a fixed target structure. Connect a collection to Partner sequences.")
            if not target_pdb or not (partner_sequence or partner_records):
                raise ValueError("AlphaFold2 Initial Guess needs a target PDB path and partner protein sequence.")
            target_chains = [value for value in re.split(r"[,;\s]+", str(molecule_task.get("target_chain_id") or "A")) if value]
            target_inputs = {"input_mode": "target_template", "target_pdb": str(_path(target_pdb)),
                             "target_chains": target_chains}
            if partner_records:
                if len(partner_records) > 32:
                    raise ValueError("AlphaFold2 Initial Guess accepts up to 32 independent inputs per batch.")
                if any(not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", row["protein_sequences"])
                       for row in partner_records):
                    raise ValueError("Each AlphaFold2 partner record must be one chain using standard amino-acid letters.")
                target_inputs = {"batch_inputs": [
                    {**target_inputs, "partner_sequence": row["protein_sequences"]} for row in partner_records
                ]}
            else:
                target_inputs["partner_sequence"] = partner_sequence
            return {
                "schema_version": 1,
                "workflow": "refolding.af2_initial_guess_input",
                "parameters": {
                    "job_name": name, **target_inputs,
                    "num_recycles": int(p.get("num_recycles", 3)),
                    "model_count": int(p.get("model_count", 1)),
                    "multimer": bool(p.get("multimer", True)),
                    "msa_source": p["msa_source"], "msa_max_depth": int(p.get("msa_max_depth", 1024)),
                    "seed": int(p.get("seed", 0)),
                },
            }
        if kind == "rf3":
            for name_in_request, saved in RF3_MOLECULE_NAMES.items():
                if saved in p:
                    p[name_in_request] = p.pop(saved)
        direct_engines = {"af3": "alphafold3", "boltz2": "boltz2", "rf3": "rf3_foundry"}
        engine = direct_engines.get(kind) or OPTIMIZED_PREDICTION_NODE_ENGINES.get(kind)
        if engine:
            return _optimized_prediction_request(engine, p, source, name)
    if kind == "boltz2":
        # Use the same MSA-aware Boltz-2 runner as the prediction tile. The
        # legacy initial-guess adapter only injected an MSA when a benchmark
        # CSV happened to be supplied, despite the graph tile promising one.
        p.setdefault("target_use_msa", True)
        return _optimized_prediction_request("boltz2", p, source, name)
    if kind == "surface_analysis":
        target = source.get("target") or {}
        target_pdb = target.get("target_pdb")
        chains = p.get("chain_ids") or target.get("target_chains") or []
        chains = [value for value in re.split(r"[,;\s]+", chains) if value] if isinstance(chains, str) else list(chains)
        if not target_pdb or not chains:
            raise ValueError("Protein Surface Analysis needs a connected target with selected protein chains.")
        masif_chain_id = str(p.get("masif_chain_id") or chains[0])
        if masif_chain_id not in chains:
            raise ValueError("Choose a MaSIF-seed chain from the chains selected for surface analysis.")
        return {
            "schema_version": 1,
            "workflow": workflow,
            "parameters": {
                "target_pdb": target_pdb,
                "chain_ids": chains,
                "pesto_interface": p.get("pesto_interface", "protein"),
                "scannet_mode": p.get("scannet_mode", "interface"),
                "scannet_use_msa": bool(p.get("scannet_use_msa", False)),
                "masif_chain_id": masif_chain_id,
            },
        }
    if kind == "rfdiffusion_beta_pairing":
        inherited = source.get("target") or {}
        p["target_pdb"] = p.get("target_pdb") or inherited.get("target_pdb") or None
        inherited_chains = inherited.get("target_chains") or []
        if isinstance(inherited_chains, str):
            inherited_chains = [value for value in re.split(r"[,;\s]+", inherited_chains) if value]
        p["target_chain"] = p.get("target_chain") or (inherited_chains[0] if len(inherited_chains) == 1 else "")
        p["job_name"] = name
        return {"schema_version": 1, "workflow": workflow, "parameters": p}
    from mn_molecular_design_studio import inverse_folding_input
    if kind in inverse_folding_input.ENGINES:
        p.pop('sequence_stage', None)
        p.pop('optimization_enabled', None)
        if source.get("candidates_jsonl"):
            p.update(source_run_dir=source["run_dir"], candidates_jsonl=source["candidates_jsonl"])
        elif source.get("structure_paths"):
            p["structure_paths"] = source["structure_paths"]
        else:
            target = source.get("target") or {}
            p["structure_path"] = target.get("target_pdb")
            if not p.get("design_chains"):
                chains = target.get("target_chains") or []
                p["design_chains"] = chains if isinstance(chains, str) else ",".join(chains)
        if kind == "caliby" and not p.get("constraints_csv"):
            p.pop("constraints_csv", None)
        p["job_name"] = name
        return {"schema_version": 1, "workflow": workflow, "parameters": p}
    from mn_molecular_design_studio import generator_input
    if kind in generator_input.ENGINES:
        inherited=source.get('target') or {}
        own=bool(p.get('target_pdb'))
        p['target_pdb']=p.get('target_pdb') or inherited.get('target_pdb') or None
        chains = p.get("target_chains") if own or p.get("task") == "multichain" else inherited.get("target_chains", p.get("target_chains"))
        p['target_chains']=[v for v in re.split(r'[,;\s]+',chains) if v] if isinstance(chains,str) else list(chains or [])
        if not own and not p.get('hotspots'):p['hotspots']=inherited.get('hotspots','')
        if NODE_CATALOG[kind].get('hotspot_support') == 'unsupported':
            p['hotspots'] = ''
        if p.get('task') in {'unconditional','symmetry'}:p.update(target_pdb=None,target_chains=[],hotspots='')
        for key in ('scaffold_pdb','scaffold_ss_file','scaffold_adj_file','target_ss_file','target_adj_file'):
            if key in p:p[key]=p[key] or None
        p['campaign_name']=name
        return {'schema_version':1,'workflow':workflow,'parameters':p}
    if kind in {"complexa", "complexa_generator"}:
        target=_generation_target(p,source)
        p.update(target_pdb=target.get('target_pdb',''),target_chains=target['target_chains'],hotspots=target.get('hotspots',''),campaign_name=name)
        if p.get('pipeline_task', 'protein_binder') != 'protein_binder':p.update(target_chains=[],hotspots='')
        return {"schema_version":1,"workflow":workflow,"parameters":p}
    if NODE_CATALOG[kind]["category"] in {"Design engine", "Design pipeline"}:
        target = source.get("target") or {}
        native_bindcraft = kind in {"bindcraft2", "bindcraft2_generator", "turbocraft2"}
        if not target.get("target_pdb") and not (native_bindcraft and target.get("target_sequence")):
            raise ValueError("This design step needs a target structure.")
        p.update(target_pdb=target.get("target_pdb"), target_chains=target.get("target_chains", []), hotspots=target.get("hotspots", ""), campaign_name=name)
        if NODE_CATALOG[kind].get("hotspot_support") == "unsupported":
            p["hotspots"] = ""
        if NODE_CATALOG[kind].get("coldspot_support") == "unsupported":
            p.pop("coldspots", None)
            p.pop("non_binding_residues", None)
        if native_bindcraft:
            p["coldspots"] = p.get("coldspots") or target.get("coldspots", "")
            if target.get("target_sequence"):
                if p.get("distributed_campaign"):
                    raise ValueError("BindCraft2 sequence inputs use native jobs. Clear the distributed campaign objective on this step.")
                if not target.get("target_fasta"):
                    raise ValueError("The sequence Target step has no staged FASTA.")
                p.update(target_type="sequence", target_fasta=target["target_fasta"],
                         target_pdb=None, target_chains=[], hotspots="", coldspots="")
        elif kind in {"boltzgen", "boltzgen_generator"}:
            p["non_binding_residues"] = p.get("non_binding_residues") or target.get("coldspots", "")
        if kind == "rfd3":
            length = str(p.pop("binder_length"))
            match = re.fullmatch(r"(\d+)(?:-(\d+))?", length)
            if not match or int(match[1]) < 1 or int(match[2] or match[1]) < int(match[1]):
                raise ValueError("Binder length must be a positive length or range, such as 74 or 60-100.")
            if not p.get("ori_token"):
                p.pop("ori_token", None)
            p.update(task="protein_binder", target_structure=p.pop("target_pdb"), length_min=int(match[1]), length_max=int(match[2] or match[1]), job_name=p.pop("campaign_name"))
        elif kind == "rfdiffusion":
            from mn_molecular_design_studio.engine.workflow_engine.workflows.design import default_target_contig
            p["contig"] = default_target_contig(Path(p["target_pdb"]), p["target_chains"], p["binder_length"])
            if not p["contig"]:
                raise ValueError("RFdiffusion requires a PDB target with readable selected chains.")
            p["run_vanilla_pipeline"] = False
        elif kind in {"genie3", "genie3_pipeline"}:
            p["run_mode"] = "generation_only" if kind == "genie3" else "full_vanilla_pipeline"
        elif kind in {"pxdesign", "pxdesign_pipeline"}:
            p["run_mode"] = "generation_only" if kind == "pxdesign" else "pipeline"
        elif native_bindcraft:
            from mn_molecular_design_studio.pipeline_graph import bindcraft2_native_overrides

            overrides = bindcraft2_native_overrides(p)
            p.pop("engine_overrides_json", None)
            if not str(p.get("scaffold_edits") or "").strip():
                p.pop("scaffold_edits", None)
            if overrides:
                p["engine_overrides"] = overrides
            modality = p["modality"]
            objective = p.pop("conformational_objective", "none")
            if objective != "none":
                p["modality"] = [modality, objective]
            if modality != "homo_oligomer":
                p.pop("binder_copies", None)
            if modality != "multidomain":
                p.pop("number_of_domains", None)
            second = p.pop("second_target", {})
            if second.get("second_target_pdb") and objective == "none" and not target.get("target_sequence"):
                p["second_target_pdb"] = second["second_target_pdb"]
                p.update({f"second_target_{key}": second[key]
                          for key in ("chains", "hotspots", "coldspots", "goal", "strength") if key in second})
            if p.get("workers_per_gpu") == "auto":
                p.pop("workers_per_gpu")
            count = int(p.pop("num_designs"))
            if kind == "bindcraft2_generator":
                p.update(number_of_final_designs=1, max_trajectories=count)
            else:
                limit = int(p.pop("max_trajectories", 0)) or count
                p.update(number_of_final_designs=count, max_trajectories=limit)
            campaign = p.get("distributed_campaign")
            if campaign is not None:
                campaign = {**campaign, "generator_id": "bindcraft2"}
                campaign.setdefault("seed", int(p.get("campaign_seed") or 0))
                from mn_molecular_design_studio.engine.workflow_engine.workflows.distributed_campaign import validate_campaign_config
                p["distributed_campaign"] = validate_campaign_config(campaign)
        elif kind in {"boltzgen", "boltzgen_generator"}:
            if kind == "boltzgen_generator":
                p.pop("budget", None)
            else:
                p["budget"] = p.get("budget") or p["num_designs"]
            if p["task"] == "redesign":
                if not p["hotspots"]:
                    raise ValueError("Select at least one residue to redesign.")
                p.update(redesign_residues=p["hotspots"], hotspots="", non_binding_residues="", binder_length="1")
            elif p["task"] in {"nanobody", "cyclotide"}:
                p["binder_length"] = "1" if p["task"] == "nanobody" else "32"
            if not p["hotspots"] and "filter_binding_site_adherence" in p:
                p["filter_binding_site_adherence"] = False
        elif kind == "protpardelle_pipeline":
            p["num_mpnn_seqs"] = int(p.pop("sequences"))
        elif kind == "esm_binder":
            chains = p.pop("target_chains")
            if len(chains) != 1:
                raise ValueError("ESMFold2 Binder Design currently accepts one target chain.")
            p["target_chain"] = chains[0]
            p["hotspots"] = params.get("hotspots", "")
    elif kind == "af3" or kind in OPTIMIZED_PREDICTION_NODE_ENGINES:
        engine = "alphafold3" if kind == "af3" else OPTIMIZED_PREDICTION_NODE_ENGINES[kind]
        return _optimized_prediction_request(engine, p, source, name)
    elif kind in {"abmpnn", "ligandmpnn", "foundry_mpnn"}:
        from mn_molecular_design_studio import mpnn_input

        if source.get("candidates_jsonl"):
            p.update(source_run_dir=source["run_dir"], candidates_jsonl=source["candidates_jsonl"])
        else:
            target = source.get("target") or {}
            if _sequence_only_target(target) or not target.get("target_pdb"):
                raise ValueError("Connect a structure or candidate collection to this sequence design step.")
            p["structure_path"] = str(_path(target["target_pdb"]))
            p["design_chains"] = p.get("design_chains") or ",".join(mpnn_input.chain_list(target.get("target_chains")))
        if kind == "abmpnn":
            p["num_seq_per_target"] = int(p.pop("sequences", 1))
            p["cdr_regions"] = [
                region for region, enabled in (
                    ("CDR1", p.pop("redesign_cdr1", True)),
                    ("CDR2", p.pop("redesign_cdr2", True)),
                    ("CDR3", p.pop("redesign_cdr3", True)),
                ) if enabled
            ]
            if not p["cdr_regions"]:
                raise ValueError("Select at least one CDR region for AbMPNN redesign.")
            p["seed"] = int(p.get("seed") or 0) or None
            p["job_name"] = name
            # Validate common sequence-design controls; the dedicated workflow
            # pins the model to AbMPNN and derives fixed framework residues from SAbR.
            p = mpnn_input.prepare(p | {"model_type": "ab_mpnn", "backend": "shared_ligandmpnn"}, require_input=True)
            from mn_molecular_design_studio.engine.workflow_engine.workflows.mpnn import run_abmpnn_sequence_design
            allowed = inspect.signature(run_abmpnn_sequence_design).parameters
            p = {key: value for key, value in p.items() if key in allowed}
        else:
            p["num_seq_per_target"] = int(p.pop("sequences")) * int(p.pop("number_of_batches", 1))
            p["noise_level"] = float(p["noise_level"]) if p.get("noise_level") not in (None, "") else None
            p["job_name"] = name
            p = mpnn_input.prepare(p, require_input=True)
            from mn_molecular_design_studio.engine.workflow_engine.workflows.mpnn import run_mpnn_sequence_design
            allowed = inspect.signature(run_mpnn_sequence_design).parameters
            p = {k: v for k, v in p.items() if k in allowed}
    else:
        p.update(source_run_dir=source["run_dir"], candidates_jsonl=source["candidates_jsonl"])
        if kind in {"rf3", "boltz2", "af2", "protenix"}:
            p["require_monomer_success"] = False
            if kind == "rf3":
                for option in RF3_MOLECULE_ONLY:
                    p.pop(option, None)
                target = source.get("target") or {}
                if _sequence_only_target(target):
                    p["use_target_template"] = False
                elif p.get("use_target_template") and target.get("target_pdb") and target.get("pipeline_task") not in {"ligand_binder", "motif_ligand"}:
                    p["target_template"] = {key: target.get(key) for key in ("target_pdb", "target_chains")}
            if kind == "af2":
                from mn_molecular_design_studio.prediction_configuration import af2_input_settings, af2_mode

                p = af2_input_settings(p)
                p["af2_validation_mode"], p["use_initial_guess"] = af2_mode(
                    p.get("af2_validation_mode"), p.get("use_initial_guess"), legacy_initial_guess=True)
            if kind == "boltz2":
                p.pop("use_target_msa", None)  # This adapter always uses shared target MSA preparation.
        elif kind in {"openfold3_legacy", "protenix_cli", "boltzgen_fold_batch"}:
            # These standalone cofolding tiles consume normalized candidate
            # collections directly. Pipeline candidates may come from design,
            # generation, sequence redesign, or a preceding predictor, so do
            # not require the old monomer-refolding stage gate here.
            p["require_monomer_success"] = False
    return {"schema_version": 1, "workflow": workflow, "parameters": p}


def _submit(request: dict, parent: Path, node: dict, *, owner_id: str, project_id: str, gpu_device: str,
            numbering=None) -> Path:
    from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import submit_workflow_request
    from mn_molecular_design_studio.workspace import mark_studio_job
    request = copy.deepcopy(request)
    # Graph-produced intermediates stay in the workflow's ordinary outputs.
    # Curated database promotion remains an explicit, separate user action.
    request["database_collection_policy"] = "none"
    from mn_molecular_design_studio.quality_tools import WORKFLOWS as quality_workflows, uses_parallel_cpu
    workflow = str(request.get("workflow", ""))
    tile = pipeline_tile_workflows.WORKFLOWS.get(workflow)
    if tile or workflow in {"refolding.optimized_prediction", "refolding.af3_jax_cofolding"}:
        from mn_molecular_design_studio.localfold import apply_user_terms_acceptance
        request = apply_user_terms_acceptance(request, user_id=owner_id)
    cpu_analysis = workflow == "ligand.md.analysis" or workflow.startswith("analysis.") and not quality_workflows.get(workflow, {}).get("gpu", False)
    request["resources"] = {**request.get("resources", {}), "gpu_device": "none" if cpu_analysis or workflow in {"design.kejia_idr", "design.peptide_trap"} else gpu_device}
    if not uses_parallel_cpu(workflow):
        request["resources"].setdefault("cpu_cores", 4)
    if node.get("data", {}).get("kind") in RFD4_DESIGN_NODES | RFD4_FOLDING_NODES:
        request["resources"]["cpu_cores"] = request["parameters"].get("cpu_cores", 8)
    if node.get("data", {}).get("kind") in {"rfd3", "rfdiffusion_beta_pairing", "bindcraft2", "bindcraft2_generator", "turbocraft2"}:
        request["resources"]["cpu_cores"] = request["parameters"].get("cpu_cores", 4)
    if tile:
        if request["parameters"].get("cpu_cores") is not None:
            request["resources"]["cpu_cores"] = request["parameters"]["cpu_cores"]
        tile_device = request["parameters"].get("gpu_device")
        if tile.cpu or request["parameters"].get("use_gpu") is False or tile_device in {"cpu", "none"}:
            request["resources"]["gpu_device"] = "none"
        elif tile_device is not None and (gpu_device == "all" or gpu_device == "auto" and tile_device != "all"):
            request["resources"]["gpu_device"] = str(tile_device)
        if "gpu_device" in request["parameters"]:
            request["parameters"]["gpu_device"] = request["resources"]["gpu_device"]
    if request["resources"]["gpu_device"] == "none":
        request["resources"]["min_vram_gb"] = 0
    parameters = request.get("parameters", {})
    if workflow in {"refolding.optimized_prediction", "refolding.esmfold_monomer"}:
        request["resources"]["cpu_cores"] = int(parameters.get("cpu_cores", 4))
    if workflow == "ligand.md.analysis" and isinstance(parameters, dict):
        request["resources"]["cpu_cores"] = int(parameters.get("cpu_cores") or request["resources"].get("cpu_cores", 8))
    distributed_campaign = parameters.get("distributed_campaign") if isinstance(parameters, dict) else None
    campaign_capability = None
    if isinstance(distributed_campaign, dict) and distributed_campaign.get("enabled"):
        from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import WORKFLOWS
        from mn_molecular_design_studio.engine.workflow_engine.workflows.generator_capabilities import generator_capabilities
        registered = WORKFLOWS.get(workflow)
        if registered:
            try:
                campaign_capability = generator_capabilities(registered.tool)
            except ValueError:
                campaign_capability = None
    if campaign_capability and campaign_capability.campaign_adapter:
        distributed_campaign.setdefault("gpu_selection", str(gpu_device))
        request["parameters"]["distributed_campaign"] = distributed_campaign
        request["resources"]["gpu_device"] = "none"
        request["resources"]["min_vram_gb"] = 0
    if workflow in {"design.kejia_idr", "design.peptide_trap"}:
        request["resources"]["cpu_cores"] = int(request["parameters"].get("cpu_cores", 4))
    if node.get('candidate_batch') and request['resources']['gpu_device'] not in {'none', 'cpu'}:
        from mn_molecular_design_studio.cluster.gpu_runtime import profiles, request_images, compatible
        from mn_molecular_design_studio.cluster.capabilities import gpu_details
        runtime_profiles = profiles(request_images(request))
        devices = gpu_details()
        eligible = [i for i, device in devices.items() if compatible(device, runtime_profiles)]
        selector = str(request['resources']['gpu_device'])
        if runtime_profiles and not eligible:
            raise ValueError('No local GPU satisfies the installed CUDA binary targets.')
        if runtime_profiles and selector not in {'all', 'auto', 'any'} and any(i not in eligible for i in selector.removeprefix('device=').split(',')):
            raise ValueError('The selected GPU does not satisfy the installed CUDA binary targets.')
        if selector in {'auto', 'any'} and runtime_profiles and set(eligible) != set(devices):
            from mn_molecular_design_studio.engine.workflow_engine.core.gpu import workflow_gpu_count

            count = workflow_gpu_count(workflow, parameters)
            if len(eligible) < count:
                raise ValueError(f'This step requires {count} GPUs compatible with the installed CUDA runtimes.')
            offset = int(node.get('batch_offset', 0)) % len(eligible)
            request['resources']['gpu_device'] = ','.join((eligible[offset:] + eligible[:offset])[:count])
        elif selector == 'all' and runtime_profiles and set(eligible) != set(devices):
            raise ValueError('The requested GPU group includes an incompatible CUDA architecture.')
    if request["resources"]["gpu_device"] in {"auto", "any"}:
        from mn_molecular_design_studio.engine.workflow_engine.core.gpu import workflow_gpu_count

        request["resources"]["gpu_count"] = workflow_gpu_count(workflow, parameters)
    else:
        request["resources"].pop("gpu_count", None)
    path = parent / "requests" / f"{node['id']}.json"
    # Workflow submission resolves relative paths against the request file's
    # parent directory. `write_json` stores managed paths relative to the
    # enclosing run directory instead, which is a different base here because
    # requests live in a subdirectory. Keep these operational requests as JSON
    # with their absolute/portable input paths intact.
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(request, indent=2, sort_keys=True) + "\n")
    shared_campaign_child = bool(
        isinstance(distributed_campaign, dict) and distributed_campaign.get("_shared_objective")
    )
    # Publish lineage with the initial job metadata. Results can index the
    # child as soon as it exists, and shared controllers also need this link.
    from mn_molecular_design_studio.cluster import config as cluster_config
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import submission_tags
    parent_metadata = read_json(parent / "metadata.json")
    pipeline_name = read_json(parent / "input.json").get("params", {}).get("pipeline_name", "Pipeline")
    with submission_tags(studio_owner_id=owner_id, studio_project_id=project_id,
                         studio_development_mode=bool(parent_metadata.get("studio_development_mode")),
                         parent_run_id=parent.name, pipeline_parent_node_id=cluster_config.identity(),
                         pipeline_parent_run_dir=str(parent),
                         campaign_id=parent.name, campaign_name=pipeline_name, graph_node_id=node["id"],
                         **({"target_residue_numbering": numbering} if numbering else {})):
        result = submit_workflow_request(path, defer_dispatch=True) if shared_campaign_child else submit_workflow_request(path)
    mark_studio_job(result, owner_id=owner_id, project_id=project_id)
    child = _path(result["job"]["run_dir"])
    if shared_campaign_child:
        from mn_molecular_design_studio.engine.workflow_engine.core.local_worker import spawn_worker_for_run
        spawn_worker_for_run(child)
    return child


def _child_output(child: Path, target: dict) -> dict:
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import read_candidates
    candidate_path = child / "artifacts" / "normalized_candidates" / "candidates.jsonl"
    if not candidate_path.is_file():
        raise ValueError(f"Job {child.name} completed without a candidate collection.")
    from mn_molecular_design_studio import candidate_sets
    candidates = list(candidate_sets.iter_candidates(dict(run_dir=str(child), candidates_jsonl=str(candidate_path))))
    provenance = dict(input=read_json(child / "input.json"), metadata=read_json(child / "metadata.json"),
                      result_metrics=read_json(child / "result.json").get("metrics", {}),
                      native_execution=read_json(child / 'native_execution.json'))
    params=read_json(child/'input.json').get('params',{})
    if params.get('generator_only') and not target.get('identity'):
        target=_generation_target(params)
    # Bundled tools retain intermediate stage records; the next node receives
    # only final outputs, rather than redesigning/refolding all three pools.
    final = [c for c in candidates if c.get("metrics", {}).get("candidate_pool_level") == "native_pipeline"]
    if final and len(final) != len(candidates):
        output = _local_source(child, "final_outputs", _absolute_candidates({"run_dir": str(child), "candidates_jsonl": str(candidate_path)}), target)
        rows = [c for c in _absolute_candidates(output) if c.get("metrics", {}).get("candidate_pool_level") == "native_pipeline"]
        output = _local_source(child, "final_outputs", rows, target)
        output.update(review_candidates_jsonl=str(candidate_path), source_run_id=child.name, source_provenance=provenance)
        return output
    return {"run_dir": str(child), "candidates_jsonl": str(candidate_path), "target": target, "candidate_count": len(candidates),
            "source_run_id": child.name, "source_provenance": provenance, "stage_counts": candidate_sets.native_counts(provenance)}


def _tile_output(kind: str, child: Path, target: dict, *, owner_id: str, project_id: str) -> dict:
    tile = pipeline_tile_workflows.TILES[kind]
    result = read_json(child / "result.json")
    counts = result.get("metrics") or {}
    output = pipeline_tile_workflows.artifact_output(tile, child, result)
    output.update(target=target, candidate_count=0)
    if tile.output in {"candidates", "prediction"}:
        output.update(_child_output(child, target))
    elif tile.output == "analysis":
        output.update(_child_analysis_output(child, target))
    elif tile.output == "md_trajectory":
        from mn_molecular_design_studio.md_sources import discover_source_options
        from mn_molecular_design_studio.md_pipeline import source_output
        options = discover_source_options({"run_dir": str(child)})
        if len(options) != 1:
            raise ValueError("Connect Saved MD run to choose the production segment explicitly.")
        option = options[0]
        topology_paths = option["topology_paths"]
        if not topology_paths:
            raise ValueError("The MD production trajectory has no recorded compatible topology.")
        output.update(source_output({
            "source_run_dir": str(child), "option_id": option["option_id"],
            "topology_relative_path": Path(topology_paths[0]).relative_to(child).as_posix(),
        }, owner_id=owner_id, project_id=project_id))
    output["tile_run"] = {"run_dir": str(child), "run_id": child.name, "task_group": child.parent.name,
                          "workflow": tile.workflow, "label": tile.label, "metrics": counts}
    paths = [child / "result.json"]
    if output.get("tile_artifact"):
        artifact = Path(output["tile_artifact"]["path"])
        paths.append(artifact)
        if tile.output == "prepared_amber_system":
            from mn_molecular_design_studio.md_amber_system import original_input_paths

            paths.extend(original_input_paths(artifact).values())
    if output.get("candidates_jsonl"):
        paths.append(_path(output["candidates_jsonl"], child))
    output.setdefault("content_manifest", {}).update({str(path): file_digest(path) for path in paths})
    return output


def _attach_refold_input_references(output: dict, source: dict, parent: Path, node_id: str) -> dict:
    """Keep the exact input backbone alongside each refolded result for pose RMSD."""
    source_rows = _absolute_candidates(source) if source.get("candidates_jsonl") else []
    by_id = {str(row.get("candidate_id") or ""): row for row in source_rows}
    rows = _absolute_candidates(output)
    for row in rows:
        raw = dict(row.get("raw_metadata") or {})
        direct = raw.get("source_candidate") if isinstance(raw.get("source_candidate"), dict) else {}
        possible_ids = [str(value) for value in row.get("parents") or [] if str(value)]
        if direct.get("candidate_id"):
            possible_ids.insert(0, str(direct["candidate_id"]))
        reference = next((by_id[value] for value in possible_ids if value in by_id), None)
        if reference is None and direct:
            reference = direct
        if not reference:
            continue
        raw.setdefault("source_candidate", copy.deepcopy(reference))
        structure = reference.get("complex_pdb") or reference.get("binder_pdb")
        if not structure:
            continue
        raw["pipeline_refold_input"] = {
            "complex_pdb": str(structure),
            "binder_chains": list(reference.get("binder_chains") or []),
            "target_chains": list(reference.get("target_chains") or []),
            "source_candidate_id": str(reference.get("candidate_id") or ""),
        }
        row["raw_metadata"] = raw
    result = _local_source(parent, f"{node_id}_pose_inputs", rows, output.get("target"))
    for key in ("source_run_id", "source_provenance", "candidate_execution", "partial_pool"):
        if key in output:
            result[key] = output[key]
    return result


def _candidate_identity_links(candidate: dict) -> list[str]:
    """Return only explicit candidate identifiers that can safely join evidence."""
    links: list[str] = []
    candidate_id = candidate.get("candidate_id")
    if candidate_id:
        links.append(str(candidate_id))
    links.extend(str(value) for value in candidate.get("parents") or [] if value)
    raw = candidate.get("raw_metadata") if isinstance(candidate.get("raw_metadata"), dict) else {}
    for key in ("source_candidate_id", "native_candidate_id", "analysis_source_candidate_id"):
        if raw.get(key):
            links.append(str(raw[key]))
    refold = raw.get("pipeline_refold_input") if isinstance(raw.get("pipeline_refold_input"), dict) else {}
    if refold.get("source_candidate_id"):
        links.append(str(refold["source_candidate_id"]))
    source_candidate = raw.get("source_candidate") if isinstance(raw.get("source_candidate"), dict) else {}
    if source_candidate.get("candidate_id"):
        links.append(str(source_candidate["candidate_id"]))
    source_metadata = source_candidate.get("raw_metadata") or {}
    if source_metadata.get("studio_molecule_id"):
        links.append(str(source_metadata["studio_molecule_id"]))
    return list(dict.fromkeys(links))


def _ipsae_design_cofold_inputs(parent: Path, node_id: str, parents: list[str], upstream: list[dict], nodes: dict) -> dict | None:
    """Join direct design and independent cofold inputs by exact candidate lineage."""
    designs: list[tuple[str, dict]] = []
    predictions: list[tuple[str, dict]] = []
    passthrough: list[tuple[str, dict]] = []
    target = {}
    for source_node, source in zip(parents, upstream):
        target = target or source.get("target") or {}
        if source.get("run_sources"):
            raise ValueError(
                "Connect the design and cofold candidate collections directly to ipSAE & Structure Analysis. "
                "Separate saved Run collections cannot yet be identity-joined before execution."
            )
        rows = _absolute_candidates(source) if source.get("candidates_jsonl") else []
        category = NODE_CATALOG[nodes[source_node]["data"]["kind"]]["category"]
        if category in {"Design engine", "Design pipeline", "Sequence design"}:
            designs.extend((source_node, row) for row in rows)
        elif category == "Structure prediction":
            predictions.extend((source_node, row) for row in rows)
        else:
            stages = {str(row.get("stage") or "") for row in rows}
            if any(stage.startswith(("generation.", "sequence_design")) for stage in stages):
                designs.extend((source_node, row) for row in rows)
            elif any(stage in {"complex_refolding", "analysis"} for stage in stages):
                predictions.extend((source_node, row) for row in rows)
            else:
                passthrough.extend((source_node, row) for row in rows)

    if not designs or not predictions:
        return None

    by_design_id: dict[str, list[tuple[str, dict]]] = {}
    for source_node, row in designs:
        candidate_id = str(row.get("candidate_id") or "")
        if candidate_id:
            by_design_id.setdefault(candidate_id, []).append((source_node, row))

    joined_rows = []
    for prediction_node, prediction in predictions:
        raw = copy.deepcopy(prediction.get("raw_metadata") or {})
        existing = raw.get("source_candidate") if isinstance(raw.get("source_candidate"), dict) else None
        matches = []
        for identity in _candidate_identity_links(prediction):
            matches.extend(by_design_id.get(identity, []))
        unique_matches = {(source_node, str(row.get("candidate_id") or "")): (source_node, row)
                          for source_node, row in matches}
        if len(unique_matches) == 1:
            design_node, design = next(iter(unique_matches.values()))
            raw["source_candidate"] = copy.deepcopy(design)
            raw.pop("unmatched_upstream_source_candidate", None)
            raw["analysis_design_pairing"] = {
                "status": "matched",
                "method": "exact_candidate_identity",
                "design_candidate_id": str(design.get("candidate_id") or ""),
                "prediction_candidate_id": str(prediction.get("candidate_id") or ""),
                "design_node_id": design_node,
                "cofold_node_id": prediction_node,
            }
        elif not unique_matches:
            if existing:
                raw["unmatched_upstream_source_candidate"] = existing
                raw.pop("source_candidate", None)
            raw["analysis_design_pairing"] = {
                "status": "unmatched",
                "reason": "No exact candidate or parent identity linked this cofold result to the connected design collection.",
                "prediction_candidate_id": str(prediction.get("candidate_id") or ""),
                "cofold_node_id": prediction_node,
            }
        else:
            raw["analysis_design_pairing"] = {
                "status": "ambiguous",
                "reason": "Candidate identity matched more than one connected design; structural comparison is withheld.",
                "prediction_candidate_id": str(prediction.get("candidate_id") or ""),
                "candidate_ids": sorted({candidate_id for _, candidate_id in unique_matches}),
                "cofold_node_id": prediction_node,
            }
            if existing:
                raw["unmatched_upstream_source_candidate"] = existing
                raw.pop("source_candidate", None)
        candidate = copy.deepcopy(prediction)
        candidate["raw_metadata"] = raw
        joined_rows.append(candidate)

    # A direct collection input can itself contain candidate rows. Preserve such
    # rows only when no explicit design/cofold branch classifies them.
    if passthrough:
        joined_rows.extend(copy.deepcopy(row) for _, row in passthrough)
    source = _local_source(parent, f"{node_id}_design_cofold_join", joined_rows, target)
    source["analysis_input_join"] = {
        "mode": "direct_design_and_cofold",
        "design_candidate_count": len(designs),
        "cofold_candidate_count": len(predictions),
        "matched_count": sum(row.get("raw_metadata", {}).get("analysis_design_pairing", {}).get("status") == "matched" for row in joined_rows),
        "unmatched_count": sum(row.get("raw_metadata", {}).get("analysis_design_pairing", {}).get("status") == "unmatched" for row in joined_rows),
        "ambiguous_count": sum(row.get("raw_metadata", {}).get("analysis_design_pairing", {}).get("status") == "ambiguous" for row in joined_rows),
    }
    return source


def _add_target_aligned_pose_rmsd(candidate: dict, parent: Path) -> dict:
    raw = candidate.get("raw_metadata") if isinstance(candidate.get("raw_metadata"), dict) else {}
    reference = raw.get("pipeline_refold_input") if isinstance(raw.get("pipeline_refold_input"), dict) else None
    if not reference:
        return candidate
    metrics = dict(candidate.get("metrics") or {})
    reference_path = Path(str(reference.get("complex_pdb") or ""))
    prediction_path = Path(str(candidate.get("complex_pdb") or ""))
    if not reference_path.is_file() or not prediction_path.is_file():
        metrics["target_aligned_binder_rmsd"] = None
        metrics["target_aligned_binder_rmsd_status"] = "missing reference or Boltz-2 complex"
        candidate["metrics"] = metrics
        return candidate
    try:
        from mn_molecular_design_studio.engine.workflow_engine.workflows import mpnn as mpnn_workflow
        from mn_molecular_design_studio.engine.workflow_engine.workflows.benchmark import _target_aligned_binder_pose_metrics

        with tempfile.TemporaryDirectory(prefix="pipeline-pose-rmsd-") as temporary:
            temp = Path(temporary)
            reference_pdb, prediction_pdb = temp / "reference.pdb", temp / "prediction.pdb"
            reference_map = mpnn_workflow._pdb_copy(reference_path, reference_pdb)
            prediction_map = mpnn_workflow._pdb_copy(prediction_path, prediction_pdb)
            ref_binder = [reference_map[chain] for chain in reference.get("binder_chains") or [] if chain in reference_map]
            ref_target = [reference_map[chain] for chain in reference.get("target_chains") or [] if chain in reference_map]
            pred_binder = [prediction_map[chain] for chain in candidate.get("binder_chains") or [] if chain in prediction_map]
            pred_target = [prediction_map[chain] for chain in candidate.get("target_chains") or [] if chain in prediction_map]
            result = _target_aligned_binder_pose_metrics(
                reference_pdb, prediction_pdb,
                reference_binder_chains=ref_binder,
                reference_target_chains=ref_target,
                prediction_binder_chains=pred_binder or ref_binder,
                prediction_target_chains=pred_target or ref_target,
            )
        metrics.update(result)
        metrics["target_aligned_binder_rmsd_status"] = result.get("pose_rmsd_status", "")
    except Exception as exc:
        metrics["target_aligned_binder_rmsd"] = None
        metrics["target_aligned_binder_rmsd_status"] = f"calculation failed: {type(exc).__name__}: {exc}"
    candidate["metrics"] = metrics
    return candidate


def _cache_valid(output: dict) -> bool:
    try:
        from mn_molecular_design_studio.cache_provenance import file_digest
        manifest = output.get("content_manifest")
        if not manifest or any(not Path(path).is_file() or file_digest(path) != digest for path, digest in manifest.items()):
            return False
        if output.get("md_source"):
            return read_json(Path(output["source_run_dir"]) / "metadata.json").get("status") == "completed"
        analysis_runs = list(output.get("analysis_runs") or [])
        if output.get("analysis_run"):
            analysis_runs.append(output["analysis_run"])
        for analysis_run in analysis_runs:
            if not analysis_run.get("success"):
                return False
            root = _path(analysis_run.get("run_dir"))
            result = read_json(root / "result.json")
            if read_json(root / "metadata.json").get("status") != "completed" or result.get("success") is not True:
                return False
            if analysis_run.get("kind") == "md_analysis":
                from mn_molecular_design_studio.md_pipeline import analysis_output
                verified = analysis_output(root)
                if any(manifest.get(path) != digest for path, digest in verified["content_manifest"].items()):
                    return False
                continue
            artifacts = result.get("outputs", {}).get("artifacts") or []
            if not artifacts or any(not _path(item["path"], root).is_file() for item in artifacts):
                return False
        if output.get("target", {}).get("target_pdb") and not _path(output["target"]["target_pdb"]).is_file():
            return False
        if output.get("analysis_run") or analysis_runs and all(run.get("kind") == "md_analysis" for run in analysis_runs):
            return True
        if output.get("tile_run") and not output.get("candidates_jsonl"):
            root = _path(output["tile_run"]["run_dir"])
            return (read_json(root / "metadata.json").get("status") == "completed"
                    and read_json(root / "result.json").get("success") is True)
        path = _path(output["candidates_jsonl"])
        if output.get("review_candidates_jsonl"):
            review_path = _path(output["review_candidates_jsonl"])
            verified_digest = manifest.get(str(review_path.resolve())) or file_digest(review_path)
            if output.get("review_digest") != verified_digest:
                return False
        root = _path(output["run_dir"])
        if read_json(root / "metadata.json").get("status") != "completed" or read_json(root / "result.json").get("success") is not True:
            return False
        from mn_molecular_design_studio.candidate_sets import iter_candidates
        rows = iter_candidates(output) if output.get("candidate_set_manifest") else _absolute_candidates(output)
        for row in rows:
            structure = row.get("complex_pdb") or row.get("binder_pdb")
            if structure and not Path(structure).is_file():
                return False
        if output.get("target", {}).get("target_pdb") and not Path(output["target"]["target_pdb"]).is_file():
            return False
        return path.is_file()
    except (OSError, ValueError, KeyError, TypeError):
        return False


def _child_analysis_output(child: Path, target: dict) -> dict:
    metadata = read_json(child / "metadata.json")
    result = read_json(child / "result.json")
    analysis_run = {
        "run_dir": str(child),
        "run_id": str(metadata.get("run_id") or child.name),
        "task_group": str(metadata.get("task_group") or "detection"),
        "tool": str(metadata.get("tool") or ""),
        "job_code": str(metadata.get("job_code") or ""),
        "success": result.get("success") is True,
    }
    output = {
        "analysis_run": {
            **analysis_run,
        },
        "target": copy.deepcopy(target),
        "candidate_count": 0,
    }
    # Candidate-aware analyses publish one measured record per input design.
    # Returning that collection lets downstream filters/Results consume the
    # analysis while attach_stage preserves the input candidate identity.
    candidates_path = child / "artifacts" / "normalized_candidates" / "candidates.jsonl"
    if candidates_path.is_file():
        from mn_molecular_design_studio.candidate_sets import iter_candidates
        source = {"run_dir": str(child), "candidates_jsonl": str(candidates_path)}
        output.update(run_dir=str(child), candidates_jsonl=str(candidates_path),
                      candidate_count=sum(1 for _ in iter_candidates(source)))
    return output


def cancel_graph_children(run_dir: Path) -> None:
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json_raw, stop_job
    from mn_molecular_design_studio.candidate_execution import cancel
    # Execution records also hold remote inputs and outputs. Cancel by job ID
    # without resolving those artifacts on the controller.
    state = read_json_raw(run_dir / "graph_execution.json")
    cancel(run_dir, state)
    for node in state.get("nodes", {}).values():
        raw = node.get("job_run_dir")
        if not raw or str(raw).startswith("cluster://"):
            continue
        child = resolve_stored_path(raw, run_dir=run_dir, must_exist=True)
        if child is None:
            continue
        metadata = read_json(child / "metadata.json")
        if metadata.get("pipeline_parent_run_dir") == str(run_dir) and metadata.get("status") in {"queued", "running", "pending"}:
            stop_job(child, reason="Parent pipeline was cancelled")


def enqueue_graph_pipeline(graph: dict, *, pipeline_name: str, owner_id: str, project_id: str, reuse_completed=True, gpu_device="auto") -> Path:
    from mn_molecular_design_studio.engine.workflow_engine.core.workflow_queue import enqueue_workflow_call
    from mn_molecular_design_studio.collection_policy import collection_scope
    from mn_molecular_design_studio import grouped_dataset_inputs
    from mn_molecular_design_studio.md_repetition import expand
    from mn_molecular_design_studio.pipeline_graph import upgrade_benchmark_refold_selection

    plan = validate_graph(graph, require_inputs=True)
    graph = plan["graph"]
    upgraded = upgrade_benchmark_refold_selection(graph)
    if upgraded is not graph:
        plan = validate_graph(upgraded, require_inputs=True)
        graph = plan["graph"]
    expanded = expand(graph)
    if expanded is not graph:
        plan = validate_graph(expanded, require_inputs=True)
        graph = plan["graph"]
    from mn_molecular_design_studio.candidate_pipeline import preflight
    if not grouped_dataset_inputs.graph_inputs(graph):
        preflight(graph, plan, project_id)
    if graph.get("template_id") == "unidock_active_learning":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.active_learning_controller import run_active_learning_pipeline
        with collection_scope("none"):
            return enqueue_workflow_call(
                run_active_learning_pipeline, task_group="campaign", tool="visual_pipeline", job_type="visual_pipeline",
                kwargs={"graph": graph, "pipeline_name": pipeline_name, "owner_id": owner_id,
                        "project_id": project_id, "reuse_completed": False, "gpu_device": "none"},
                cpu_cores=1, gpu_device="none",
            )
    with collection_scope("none"):
        return enqueue_workflow_call(run_graph_pipeline, task_group="campaign", tool="visual_pipeline", job_type="visual_pipeline",
            kwargs={"graph": graph, "pipeline_name": pipeline_name, "owner_id": owner_id, "project_id": project_id, "reuse_completed": reuse_completed, "gpu_device": gpu_device}, cpu_cores=1, gpu_device="none")


def run_graph_pipeline(graph: dict, pipeline_name: str, owner_id: str, project_id: str, reuse_completed: bool = True, gpu_device: str = "auto") -> Path:
    from mn_molecular_design_studio.binder_pipeline import apply_step_interface, native_interface_parameters, step_interface_overrides

    plan = validate_graph(graph, require_inputs=True)
    graph = plan["graph"]
    from mn_molecular_design_studio.candidate_pipeline import preflight
    from mn_molecular_design_studio import connected_ligand_screen, grouped_dataset_inputs
    grouped = grouped_dataset_inputs.graph_inputs(graph)
    if not grouped:
        preflight(graph, plan, project_id)
    job = create_job("campaign", "visual_pipeline", "visual_pipeline", {}, {"pipeline_name": pipeline_name, "graph": graph, "reuse_completed": reuse_completed, "gpu_device": "none"})
    parent = job.run_dir
    from mn_molecular_design_studio.workspace import mark_studio_job
    mark_studio_job({"job": {"run_dir": str(parent)}}, owner_id=owner_id, project_id=project_id)
    snapshot = parent / "graph_snapshot.json"
    if snapshot.exists() and json.loads(snapshot.read_text()) != graph:
        raise ValueError("A submitted pipeline snapshot cannot be edited. Submit the changed draft as a new run.")
    if not snapshot.exists():
        with snapshot.open("x") as handle:
            json.dump(graph, handle, indent=2)
    run_groups = []
    if grouped:
        from mn_molecular_design_studio.cluster.candidate_batches import actor
        from mn_molecular_design_studio.molecular_database import MolecularDatabase

        compiled_path = parent / "grouped_execution_graph.json"
        compiled = read_json(compiled_path) if compiled_path.is_file() else {}
        if not compiled:
            user = actor(owner_id, project_id, allow_development=bool(read_json(parent / "metadata.json").get("studio_development_mode")))
            expanded, run_groups = grouped_dataset_inputs.expand(graph, MolecularDatabase(), user, project_id, parent)
            plan = validate_graph(expanded, require_inputs=True, execution_graph=True)
            preflight(plan["graph"], plan, project_id)
            for group in run_groups:
                group["step_order"] = [node_id for node_id in plan["order"] if node_id in group["nodes"]]
            write_json(compiled_path, {"graph": plan["graph"], "groups": run_groups})
        else:
            run_groups = compiled["groups"]
            plan = validate_graph(compiled["graph"], require_inputs=True, execution_graph=True)
            preflight(plan["graph"], plan, project_id)
        graph = plan["graph"]
    screening = connected_ligand_screen.screen_execution_plan(plan)
    state = read_json(parent / "graph_execution.json") or {"nodes": {}, "graph_id": graph["id"]}
    node_states, outputs = state["nodes"], {}
    if history := state.get("recovery_history"):
        from mn_molecular_design_studio.pipeline_recovery import preserved_outputs

        outputs = preserved_outputs(state, history[-1]["kept"])
        for key in history[-1]["previous"]:
            if node_states[key].get("batches") and node_states[key].get("status") == "pending":
                node_states[key]["status"] = "running"
        state["status"] = "running"
    nodes = {n["id"]: n for n in graph["nodes"]}
    cache_root = scope_root(owner_id, project_id) / "cache"
    cache_root.mkdir(parents=True, exist_ok=True)
    shared_campaign = graph.get("shared_campaign")
    shared_ledger = None
    shared_ledger_path = None
    if shared_campaign:
        from mn_molecular_design_studio.engine.workflow_engine.workflows.shared_campaign import SharedCampaignLedger
        shared_ledger_path = parent / "artifacts" / "shared_campaign" / "ledger.json"
        shared_ledger = SharedCampaignLedger.create(shared_ledger_path, shared_campaign)
        state["shared_campaign"] = shared_ledger.summary()
    cancelled = [False]
    runtime_identities = {}
    handoff_sources = {}
    # Process-local only. Recovery must revalidate inputs before resuming frozen batches.
    active_handoffs = {}
    old_handler = signal.getsignal(signal.SIGTERM)
    signal.signal(signal.SIGTERM, lambda *_: cancelled.__setitem__(0, True))
    checkpoint = parent / "graph_execution.json"
    saved_progress = None

    def persist():
        nonlocal saved_progress
        if shared_ledger:
            state["shared_campaign"] = shared_ledger.summary()
        if run_groups:
            state["target_groups"] = grouped_dataset_inputs.group_results(run_groups, node_states, result_node_ids)
        digest = _checkpoint_digest(state)
        if digest == saved_progress and checkpoint.is_file():
            return
        state["updated_at"] = utc_now()
        write_json(checkpoint, state)
        saved_progress = digest
    result_node_ids = {node_id for node_id, node in nodes.items() if node["data"]["kind"] == "results"}
    group_by_node = {node_id: group for group in run_groups for node_id in group["nodes"]}
    interface_overrides = {node_id: values for node_id, node in nodes.items()
                           if (values := step_interface_overrides(node["data"]))}

    def ancestors_of(node_id):
        pending, ancestors = list(plan["incoming"][node_id]), set()
        while pending:
            ancestor = pending.pop()
            if ancestor not in ancestors:
                ancestors.add(ancestor)
                pending.extend(plan["incoming"][ancestor])
        return ancestors
    def output_for_edge(edge):
        """Select the typed output branch named by an authored canvas edge."""
        source = outputs[edge["source"]]
        ports = source.get("port_outputs") or {}
        handle = edge.get("sourceHandle", "out")
        branch = ports.get(handle)
        if branch is None:
            overrides = interface_overrides.get(edge["target"])
            if overrides and nodes[edge["source"]]["data"]["kind"] in {"target", "binder_context"}:
                target = source.get("target") or {}
                destination = nodes[edge["target"]]["data"]
                selected = apply_step_interface(target, overrides, destination["kind"], destination["params"])
                if selected is not target:
                    return {**source, "target": selected,
                            "fingerprint": fingerprint("interface_overrides", overrides, [source["fingerprint"]])}
            return source
        if not branch.get("fingerprint"):
            branch["fingerprint"] = fingerprint("canvas_port_output", {
                "source_fingerprint": source.get("fingerprint"), "port": handle,
                "candidate_digest": file_digest(_path(branch["candidates_jsonl"], branch.get("run_dir"))),
            }, [])
        return branch
    def complete(node_id, output, key, status="completed"):
        from mn_molecular_design_studio import candidate_sets
        category = NODE_CATALOG[nodes[node_id]["data"]["kind"]]["category"]
        if nodes[node_id]["data"]["kind"] == "tile_complex_prepare" and "tile_artifact" in output:
            # A cached preparation can be shared by multiple drafts. Bind the
            # ligand from this graph's verified input, never a cached selection.
            artifact = output["tile_artifact"] = dict(output["tile_artifact"])
            artifact.pop("md_pose", None)
            if pose := node_states[node_id].get("selected_md_pose"):
                artifact["md_pose"] = pose
                key = fingerprint(kind, pose, [key])
        source_parents = [output_for_edge(edge) for edge in plan["incoming_edges"][node_id]
                          if edge["source"] in outputs and not (
                              nodes[node_id]["data"]["kind"] == "prediction_af3_cuda" and edge["targetHandle"] == "target")]
        retained_sequence_source = None
        if len(source_parents) == 1 and node_id in handoff_sources:
            if category == "Sequence design" and source_parents[0].get("candidate_set_manifest"):
                retained_sequence_source = source_parents[0]
            source_parents[0] = handoff_sources[node_id]
        analysis_refs = []
        seen_analysis_refs = set()
        for item in [*source_parents, output]:
            refs = [*(item.get("analysis_runs") or []), *([item["analysis_run"]] if item.get("analysis_run") else [])]
            for ref in refs:
                identity = (str(ref.get("task_group") or "detection"), str(ref.get("run_id") or ref.get("run_dir") or ""))
                if identity not in seen_analysis_refs:
                    seen_analysis_refs.add(identity)
                    analysis_refs.append(ref)
        has_stage = category in {"Sequence design", "Structure prediction"} or category == "Analysis" and NODE_CATALOG[nodes[node_id]["data"]["kind"]].get("workflow")
        if output.get("candidates_jsonl") and source_parents and has_stage and not output.get("disabled"):
            output = candidate_sets.attach_stage(parent, node_id, output, source_parents[0], category=category,
                scientific_key=key, settings=nodes[node_id]["data"]["params"],
                evidence_namespace=nodes[node_id]["data"].get("evidence_namespace"),
                retained_sequence_source=retained_sequence_source)
        if analysis_refs:
            output["analysis_runs"] = analysis_refs
        if category == "Analysis" and source_parents:
            from mn_molecular_design_studio.complex_analysis_handoff import inherit_review
            output = inherit_review(parent, node_id, output, source_parents[0])
        handoff_sources.pop(node_id, None)
        active_handoffs.pop(node_id, None)
        from mn_molecular_design_studio.candidate_execution import inherit_partial_pool
        pool = inherit_partial_pool(output, source_parents,
                                    missing_branches=node_states.get(node_id, {}).get('missing_branches', []))
        if pool:
            output['partial_pool'] = pool
            node_states.setdefault(node_id, {})['partial'] = True
        from mn_molecular_design_studio.cache_provenance import referenced_files
        from mn_molecular_design_studio.candidate_execution import data_hashes
        references = {k: output.get(k) for k in (
            "candidates_jsonl", "review_candidates_jsonl", "candidate_set_manifest", "target",
            "molecule_task", "structure_paths", "analysis_runs", "analysis_run", "port_outputs",
        )}
        records = candidate_sets.iter_candidates(output) if output.get("candidates_jsonl") else ()
        checksums = (data_hashes(references, records=records) if output.get("candidate_set_manifest")
                     else referenced_files(references, base=output.get("run_dir"), records=records))
        output["content_manifest"] = {**output.get("content_manifest", {}), **checksums}
        if output.get("review_candidates_jsonl"):
            review_path = _path(output["review_candidates_jsonl"], output.get("run_dir"))
            output["review_digest"] = checksums.get(str(review_path.resolve())) or file_digest(review_path)
        output["fingerprint"] = key
        if output.get("candidates_jsonl"):
            candidates_path = _path(output["candidates_jsonl"], output.get("run_dir"))
            candidate_digest = checksums.get(str(candidates_path.resolve())) or file_digest(candidates_path)
            output["fingerprint"] = fingerprint(key, {
                "candidate_digest": candidate_digest, "review_digest": output.get("review_digest"),
                "artifact_digests": sorted(output["content_manifest"].values()),
                **({'partial_pool': output['partial_pool']} if output.get('partial_pool') else {}),
            }, [])
        outputs[node_id] = output
        node_states.setdefault(node_id, {}).update(status=status, output=output, fingerprint=key, candidate_count=output.get("candidate_count", 0), completed_at=utc_now())
        if (shared_ledger and shared_campaign.get('objective_type') == 'generated'
                and node_id in shared_campaign.get('generator_nodes', [])
                and output.get('candidates_jsonl') and status not in {'failed', 'blocked', 'skipped'}):
            from mn_molecular_design_studio.workflow_modes import capability
            route = capability(nodes[node_id]['data']['kind'])
            rows = candidate_sets.iter_candidates(output)
            shared_ledger.record_generated_batch(node_id, route.get('tool') or route.get('workflow') or 'unknown', list(rows))
        if (shared_ledger and shared_campaign.get('objective_type') == 'generated'
                and nodes[node_id]['data']['kind'] == 'shared_filter'
                and output.get('candidates_jsonl') and status not in {'failed', 'blocked', 'skipped'}):
            branches = sorted(set(ancestors_of(node_id)) & set(shared_campaign.get('generator_nodes', [])))
            evaluations_by_branch = {branch_id: [] for branch_id in branches}
            for row in candidate_sets.iter_candidates(output, review=True):
                info = candidate_sets.metadata(row)
                branch_id = info.get('source_node')
                if branch_id not in evaluations_by_branch:
                    continue
                decision = info.get('shared_filter') or {}
                evaluations_by_branch[branch_id].append({
                    'candidate_id': row.get('candidate_id'),
                    'native_candidate_id': info.get('native_candidate_id'),
                    'variant_id': info.get('variant_id'),
                    'status': decision.get('status', 'not_evaluated'),
                    'reasons': [item.get('status') for item in decision.get('decisions', [])
                                if item.get('status') not in {'passed', 'not_evaluated'}],
                })
            for branch_id in branches:
                shared_ledger.record_scientific_evaluations(
                    branch_id, node_id, evaluations_by_branch[branch_id],
                )
        shared_job_id = node_states[node_id].pop('shared_job_id', None)
        if shared_ledger and shared_job_id:
            terminal_job_status = 'partial' if status == 'partial' else 'failed' if status in {'failed', 'blocked'} else 'completed'
            shared_ledger.finish_job(shared_job_id, terminal_job_status)
        receipt = output.get('source_provenance', {}).get('native_execution')
        if receipt and status not in {'cached', 'skipped'}:
            node_states[node_id]['native_execution'] = receipt
        if output.get("stage_counts"):
            node_states[node_id]["stage_counts"] = output["stage_counts"]
        if node_states[node_id].get("batches") is not None:
            node_states[node_id].setdefault("stage_counts", {})["processing_jobs"] = len(node_states[node_id]["batches"])
        analyses = [*(output.get("analysis_runs") or []), *([output["analysis_run"]] if output.get("analysis_run") else [])]
        md_batch = bool(analyses) and nodes[node_id]["data"]["kind"] == "md_analysis"
        if (output.get("candidates_jsonl") or output.get("analysis_run", {}).get("success") or output.get("tile_run") or md_batch) and all(a.get("success") for a in analyses) and status not in {"cached", "partial", "failed"} and not output.get('partial_pool') and not output.get('candidate_execution', {}).get('missing_batches'):
            write_json(cache_root / f"{key}.json", {"output": output})
        persist()
    try:
        update_status(parent, "running", campaign_name=pipeline_name, current_phase="Scheduling pipeline steps")
        # Check access and freeze the selected analysis before any new engine job starts.
        references_by_node = {}
        reference_user = None
        for key in plan["order"]:
            data = nodes[key]["data"]
            if data["kind"] == "interaction_reference" and data.get("enabled", True):
                from mn_molecular_design_studio.cluster.candidate_batches import actor
                from mn_molecular_design_studio.interaction_profile import reference

                reference_user = actor(owner_id, project_id, allow_development=bool(
                    read_json(parent / "metadata.json").get("studio_development_mode")))
                references_by_node[key] = reference(data["params"], reference_user, project_id)
        while len(outputs) < len(plan["order"]):
            if cancelled[0] or read_json(parent / "metadata.json").get("status") == "cancelled":
                cancel_graph_children(parent)
                if shared_ledger and shared_campaign.get('objective_type') == 'generated':
                    shared_ledger.finish_graph(interrupted=True)
                update_status(parent, "cancelled", progress_label="Pipeline cancelled; completed results preserved")
                return parent
            progressed = False
            for node_id in plan["order"]:
                if node_id in outputs:
                    continue
                node, parents = nodes[node_id], plan["incoming"][node_id]
                current = node_states.setdefault(node_id, {"status": "pending"})
                from mn_molecular_design_studio import candidate_execution
                settings = candidate_execution.node_policy(graph, node["data"])
                if current.get("status") in {"failed", "blocked"}:
                    continue
                if (shared_ledger and shared_campaign.get('objective_type') == 'generated'
                        and node_id in shared_campaign.get('generator_nodes', [])
                        and shared_ledger.snapshot().get('status') != 'running'
                        and current.get('status') == 'pending' and not current.get('batches')
                        and not current.get('job_run_dir')):
                    current['stop_reason'] = shared_ledger.snapshot().get('termination_reason')
                    target = next((outputs[parent_id].get('target') for parent_id in parents
                                   if parent_id in outputs and outputs[parent_id].get('target')), {})
                    complete(node_id, _local_source(parent, node_id + '_objective_stop', [], target),
                             fingerprint(node_id, {'objective_stop': current['stop_reason']}, []), 'skipped')
                    progressed = True
                    continue
                kind = node["data"]["kind"]
                skip_analysis = ""
                if (kind == "pharmit_pose_match" and node["data"]["params"].get("skip_without_query")
                        and not node["data"]["params"].get("pharmacophore_query")):
                    skip_analysis = "No reference pharmacophore selected."
                if kind in {"plip", "pandamap"}:
                    shortlist_sources = [nodes[ancestor]["data"]["params"] for ancestor in ancestors_of(node_id)
                                         if nodes[ancestor]["data"]["kind"] == "docked_pose_source"]
                    filter_method = any(nodes[edge["target"]]["data"]["params"].get("contact_rule_method") == kind
                                        for edge in plan["outgoing_edges"][node_id]
                                        if nodes[edge["target"]]["data"]["kind"] == "docked_pose_rank")
                    if shortlist_sources and not filter_method and not any(params.get("run_" + kind, True) for params in shortlist_sources):
                        skip_analysis = "Optional contact analysis disabled in Docking results and target."
                if (not skip_analysis and settings['mode'] == 'sharded' and settings['incremental_cpu'] and len(parents) == 1
                        and candidate_execution.incremental_cpu_kind(node['data']['kind'])
                        and node_states.get(parents[0], {}).get('batches')):
                    upstream_state = node_states[parents[0]]
                    ready_batch = next((b for b in upstream_state['batches'] if b['status'] in {'completed', 'partial'}), None)
                    if ready_batch:
                        import sys
                        streaming_rows = json.loads(Path(ready_batch['rows_path']).read_text())
                        streaming_source = _local_source(parent, node_id + '_stream_probe', streaming_rows)
                        target = outputs.get(parents[0], {}).get('target') or next(
                            (outputs[a].get('target') for a in ancestors_of(parents[0]) if a in outputs and outputs[a].get('target')), {})
                        try:
                            streamed = candidate_execution.tick_incremental(parent, node, current, upstream_state,
                                {**streaming_source, 'target': target}, settings,
                                graph=sys.modules[__name__], owner_id=owner_id, project_id=project_id, persist=persist)
                            if streamed:
                                output, stream_key, stream_status = streamed
                                complete(node_id, output, stream_key, stream_status)
                                progressed = True
                        except Exception as exc:
                            candidate_execution.cancel(parent, {'nodes': {node_id: current}})
                            current.update(status='failed', error=str(exc)); persist(); progressed = True
                    if ready_batch or upstream_state.get('status') not in {'failed', 'blocked', 'cancelled'}:
                        continue
                failed_parents = [p for p in parents if node_states.get(p, {}).get("status") in {"failed", "blocked"}
                                  and (p not in outputs or node_states.get(p, {}).get("batches"))]
                # A shared objective can finish with qualifying candidates from
                # one branch even when another generator branch fails. Keep the
                # existing successful branches available to Results and record
                # the missing generator as partial provenance.
                shared_results_fan_in = bool(shared_campaign and node["data"]["kind"] == "results")
                benchmark_results = (node["data"]["kind"] == "results"
                                     and node["data"]["params"].get("publish_benchmark_refolds"))
                partial_fan_in = bool(
                    failed_parents
                    and (settings['failure_policy'] == 'partial' or shared_results_fan_in or benchmark_results)
                )
                if failed_parents and not partial_fan_in:
                    current.update(status="blocked", error="An upstream step failed."); persist(); progressed=True; continue
                if not all(p in outputs or partial_fan_in and p in failed_parents for p in parents):
                    continue
                if partial_fan_in:
                    current['missing_branches'] = failed_parents
                    current['partial'] = True
                    parents = [p for p in parents if p in outputs and p not in failed_parents]
                    if not parents:
                        current.update(status='blocked', error='No successful upstream branches are available.')
                        persist(); progressed = True; continue
                try:
                    kind, params = node["data"]["kind"], node["data"]["params"]
                    if kind == "tile_pose_redocking" and any(
                            edge.get("sourceHandle") == "pose_evidence" for edge in plan["outgoing_edges"][node_id]):
                        params = {**params, "workflow_parameters": {**params["workflow_parameters"],
                                                                    "export_pose_geometry": True}}
                    if kind == "shared_filter":
                        from mn_molecular_design_studio.pipeline_graph import (
                            pipeline_filter_source_tools, resolve_pipeline_binder_format,
                            resolve_pipeline_target_type,
                        )
                        params = {**params, "source_tools": pipeline_filter_source_tools(nodes, plan["incoming"], node_id)}
                        if params.get("binder_format", "auto") == "auto":
                            resolved_binder_format = resolve_pipeline_binder_format(nodes, plan["incoming"], node_id)
                            if resolved_binder_format:
                                params["resolved_binder_format"] = resolved_binder_format
                        if params.get("target_type", "structured") == "auto":
                            resolved_target_type = resolve_pipeline_target_type(nodes, plan["incoming"], node_id)
                            if resolved_target_type:
                                params["resolved_target_type"] = resolved_target_type
                    input_edges = [edge for edge in plan["incoming_edges"][node_id]
                                   if edge["source"] in parents and edge["source"] in outputs]
                    upstream = [output_for_edge(edge) for edge in input_edges]
                    source = upstream[0] if upstream else {}
                    prepare_pose = kind == "tile_complex_prepare" and parents and nodes[parents[0]]["data"]["kind"] == "filter"
                    if kind != "results" and (any(item.get("no_md_pose") for item in upstream)
                                              or prepare_pose and source.get("candidate_count") == 0):
                        current["stop_reason"] = "No passing reference pose for MD."
                        complete(node_id, {"no_md_pose": True}, fingerprint(kind, {"no_md_pose": True},
                                 [item["fingerprint"] for item in upstream]), "skipped")
                        progressed = True
                        continue
                    if prepare_pose:
                        from mn_molecular_design_studio.cluster.candidate_batches import actor
                        from mn_molecular_design_studio.screening_md import select_pose

                        selected_rows = _absolute_candidates(source)
                        user = actor(owner_id, project_id, allow_development=bool(
                            read_json(parent / "metadata.json").get("studio_development_mode")))
                        chosen = select_pose(selected_rows, parent, current, user, project_id,
                                             [node_states[a] for a in ancestors_of(node_id)], persist)
                        if chosen is None:
                            current.update(status="running", wait_reason="Retrieving the selected pose from its workstation.")
                            continue
                        current.pop("wait_reason", None)
                        current["selected_md_pose"] = chosen
                        upstream[0] = source = {**source, "target": {"target_pdb": chosen["source_pdb"]}}
                    target_input = source.get("target") or {}
                    if ((overrides := interface_overrides.get(node_id)) and target_input.get("target_pdb")
                            and not target_input.get("target_sequence")
                            and nodes[input_edges[0]["source"]]["data"]["kind"] in {"target", "binder_context"}):
                        params = native_interface_parameters(kind, params, overrides)
                    if kind in pipeline_tile_workflows.TILES or kind == "cofold_input":
                        by_port = {edge.get("targetHandle", "in"): item for edge, item in zip(input_edges, upstream)}
                        source = {**source, "workflow_inputs": by_port}
                    if kind == "prediction_af3_cuda":
                        inputs = {edge.get("targetHandle", "in"): item for edge, item in zip(input_edges, upstream)}
                        source = inputs["in"]
                        if params.get("use_target_template") and "target" in inputs:
                            source = {**source, "target": inputs["target"]["target"]}
                    if any(item.get("run_sources") for item in upstream) and len(upstream) > 1:
                        if not all(item.get("run_sources") for item in upstream):
                            raise ValueError("Process Run inputs through a compatible tool before merging them with newly generated collections.")
                        from mn_molecular_design_studio.logical_runs import reference as source_identity
                        joined = {source_identity(row): row for item in upstream for row in item["run_sources"]}
                        source = {"run_sources": list(joined.values()), "target": {}}
                    if kind == "ipsae" and len(upstream) > 1:
                        selected_refolds = next((item for item in upstream if "refold_selection" in item), None)
                        if selected_refolds is not None and selected_refolds["candidate_count"] == 0:
                            source = selected_refolds
                        else:
                            source = _ipsae_design_cofold_inputs(parent, node_id, parents, upstream, nodes) or selected_refolds or source
                    from mn_molecular_design_studio import candidate_sets, candidate_pipeline
                    if node["data"].get("enabled") is False:
                        key = fingerprint(kind, {"enabled": False}, [o["fingerprint"] for o in upstream])
                        output = _local_source(parent, node_id + "_disabled", [], source.get("target"))
                        output["disabled"] = True
                        complete(node_id, output, key, "skipped"); progressed = True; continue
                    if node["data"].get("retained_run_dir"):
                        retained = candidate_pipeline.retained_source(node, project_id)
                        key = fingerprint(kind, {"retained_run": retained, "retained_digest": file_digest(Path(retained["candidates_jsonl"])),
                            "adapter_digest": file_digest(Path(candidate_pipeline.__file__)),
                            "evidence_namespace": node["data"].get("evidence_namespace")}, [o["fingerprint"] for o in upstream])
                        cached = read_json(cache_root / f"{key}.json").get("output") if reuse_completed else None
                        output = cached if cached and _cache_valid(cached) else candidate_pipeline.replay(parent, node, source, retained, key)
                        complete(node_id, output, key, "cached" if output is cached else "completed")
                        progressed = True; continue
                    if screening and node_id == screening[0]:
                        current["status"] = "running"
                        persist()
                        output, child_state = connected_ligand_screen.run_screen(
                            parent, current, graph, input_edges, upstream, owner_id, project_id, persist)
                        for internal in screening[1]:
                            child = child_state.get("nodes", {}).get(internal, {})
                            node_states[internal] = {**child, "status": child.get("status", "skipped")}
                        key = fingerprint(kind, {"screening_run": output["screening_run"]},
                                          [item["fingerprint"] for item in upstream])
                        complete(node_id, output, key); progressed = True; continue
                    if kind == "docked_pose_source":
                        from mn_molecular_design_studio.cluster.candidate_batches import actor
                        from mn_molecular_design_studio.docked_pose_shortlist import collect

                        user = actor(owner_id, project_id, allow_development=bool(
                            read_json(parent / "metadata.json").get("studio_development_mode")))
                        if "screening_run" in source:
                            params = {**params, "docking_sources": [{
                                "source_job": source["screening_run"], "field": params["connected_score_field"],
                                "direction": params["connected_score_direction"], "threshold": params["connected_score_threshold"],
                            }]}
                        from mn_molecular_design_studio import screening_stages
                        load_poses = collect if params["pose_input"] == screening_stages.SCORES else screening_stages.restore_stage
                        rows, target, summary = load_poses(params, user, project_id)
                        output = _local_source(parent, node_id, rows, target)
                        write_json(Path(output["run_dir"]) / "docking_selection.json", summary)
                        complete(node_id, output, fingerprint(kind, params, [])); progressed = True; continue
                    if kind == "interaction_reference":
                        receipt = references_by_node[node_id]
                        directory = parent / "artifacts/pipeline_nodes" / node_id
                        directory.mkdir(parents=True, exist_ok=True)
                        write_json(directory / "reference.json", receipt)
                        complete(node_id, {"interaction_reference": receipt, "run_dir": str(directory)},
                                 fingerprint(kind, params, [receipt["digest"]]))
                        progressed = True
                        continue
                    if kind == "interaction_similarity":
                        from mn_molecular_design_studio.interaction_profile import compare, restore_profiles, write_report

                        by_port = {edge["targetHandle"]: item for edge, item in zip(input_edges, upstream, strict=True)}
                        poses = by_port["in"]
                        receipt = by_port["reference"]["interaction_reference"]
                        candidates = _absolute_candidates(poses)
                        if reference_user and any(row["raw_metadata"].get("screening_input") for row in candidates):
                            restore_profiles(candidates, reference_user, project_id)
                        rows = list(compare(candidates, receipt))
                        output = _local_source(parent, node_id, rows, poses.get("target"))
                        write_report(Path(output["run_dir"]) / "artifacts/reference_interactions.csv", rows)
                        complete(node_id, output, fingerprint(kind, params, [poses["fingerprint"], receipt["digest"]]))
                        progressed = True
                        continue
                    if kind == "tanimoto_diversity":
                        from mn_molecular_design_studio.pose_diversity import select

                        branches = {"out": [], "fail": [], "unresolved": []}
                        for row in select(_absolute_candidates(source), params):
                            branches[row["raw_metadata"]["selection"]["routed_to"]].append(row)
                        output = _local_source(parent, node_id, branches.pop("out"), source.get("target"))
                        output["port_outputs"] = {
                            port: {**_local_source(parent, f"{node_id}_{port}", rows, source.get("target")),
                                   "route_port": port}
                            for port, rows in branches.items()}
                        complete(node_id, output, fingerprint(kind, params, [source["fingerprint"]]))
                        progressed = True
                        continue
                    if kind == "compound_set_export":
                        path = parent / "artifacts" / "pipeline_inputs" / node_id / "selected-compounds.json"
                        path.parent.mkdir(parents=True, exist_ok=True)
                        poses = _absolute_candidates(source)
                        artifact = connected_ligand_screen.export_compounds(path, poses,
                            owner_id=owner_id, project_id=project_id)
                        output = {"tile_artifact": artifact}
                        if any(nodes[dest]["data"]["kind"] == "results" for dest in plan["outgoing"][node_id]):
                            # Match the first passing pose per compound used in the exported set.
                            selected = {}
                            for pose in poses:
                                selected.setdefault(str(pose["raw_metadata"]["compound_id"]), pose)
                            output.update(_local_source(parent, node_id, list(selected.values()), source.get("target")))
                        complete(node_id, output, fingerprint(kind, artifact, []))
                        progressed = True
                        continue
                    if kind == "ligand_pose_collection":
                        rows = []
                        reference_frames = set()
                        for edge, item in zip(input_edges, upstream, strict=True):
                            for row in _absolute_candidates(item):
                                if frame := row["raw_metadata"].get("pose_reference_sha256"):
                                    reference_frames.add(frame)
                                rows.append({**row, "candidate_id": edge["source"] + ":" + row["candidate_id"]})
                        if len(reference_frames) > 1:
                            raise ValueError("Collect ligand poses aligned to one receptor frame.")
                        output = _local_source(parent, node_id, rows)
                        complete(node_id, output, fingerprint(kind, params, [o["fingerprint"] for o in upstream]))
                        progressed = True
                        continue
                    if kind == "ligand_pose_consensus":
                        from mn_molecular_design_studio import screening_panel

                        inputs = list(zip(input_edges, upstream, strict=True))
                        if {e["targetHandle"] for e, _ in inputs} != {"alpha", "beta"}:
                            raise ValueError("Both receptor collections are required for comparison.")
                        inputs.sort(key=lambda pair: pair[0]["targetHandle"] != "alpha")
                        expected = [set(screening_panel.connected_engines(nodes, plan["incoming_edges"], e["source"]))
                                    for e, _ in inputs]
                        if params["comparison_mode"] == screening_panel.PANEL:
                            collections = [(nodes[edge["source"]]["data"], _absolute_candidates(item))
                                           for edge, item in inputs]
                            rows = list(screening_panel.compare_panel(collections, params, expected_engines=expected))
                        else:
                            if len(inputs) != 2:
                                raise ValueError("Choose Target panel to compare more than two receptors.")
                            rows = list(connected_ligand_screen.compare_poses(
                                _absolute_candidates(inputs[0][1]), _absolute_candidates(inputs[1][1]), params,
                                expected_engines=expected))
                        output = _local_source(parent, node_id, rows)
                        identity = {**params, "targets": [(e["source"], nodes[e["source"]]["data"]["label"]) for e, _ in inputs]}
                        complete(node_id, output, fingerprint(kind, identity, [item["fingerprint"] for _, item in inputs]))
                        progressed = True
                        continue
                    if skip_analysis:
                        output = _local_source(parent, node_id, [], source.get("target"))
                        output["disabled"] = True
                        current["detail"] = skip_analysis
                        complete(node_id, output, fingerprint(kind, params, []), "skipped")
                        progressed = True; continue
                    if kind == "docked_pose_rank":
                        from mn_molecular_design_studio.docked_pose_shortlist import rank, rank_evidence, write_shortlist_csv

                        active_edges = [(edge, item) for edge, item in zip(input_edges, upstream) if not item.get("disabled")]
                        collections = [(nodes[edge["source"]]["data"]["kind"], _absolute_candidates(item))
                                       for edge, item in active_edges]
                        if collections and all(kind == "docked_pose_assess" for kind, _ in collections):
                            rows = rank_evidence([row for _, batch in collections for row in batch], params["shortlist_limit"])
                            if len(collections) == 1:
                                from mn_molecular_design_studio.pose_comparison_reference import compare_interface_energy

                                assessment_id = active_edges[0][0]["source"]
                                control = read_json(parent / "artifacts" / "pose_controls" / assessment_id / "control.json")
                                compare_interface_energy(rows, control)
                        elif any(kind == "docked_pose_assess" for kind, _ in collections):
                            raise ValueError("Rank either worker-local pose assessments or separate analysis branches in one node.")
                        else:
                            rows = rank(collections, params["shortlist_limit"], params["contact_rule_method"])
                        output = _local_source(parent, node_id, rows, source.get("target"))
                        if collections and collections[0][0] == "docked_pose_assess":
                            write_shortlist_csv(parent, rows)
                        complete(node_id, output, fingerprint(kind, params, [item["fingerprint"] for item in upstream]))
                        progressed = True; continue
                    if kind == "run_source":
                        from mn_molecular_design_studio.run_graph import load_source
                        if not current.get("run_source_snapshot"):
                            current["run_source_snapshot"] = load_source(params["run_reference"], owner_id=owner_id,
                                project_id=project_id, selected_docking_poses=params.get("selected_docking_poses"),
                                allow_development=bool(read_json(parent / "metadata.json").get("studio_development_mode")))
                            persist()
                        output = copy.deepcopy(current["run_source_snapshot"])
                        complete(node_id, output, fingerprint(kind, output, [])); progressed = True; continue
                    if kind == "md_source":
                        from mn_molecular_design_studio.md_pipeline import selected_source_output
                        output = selected_source_output(params, owner_id=owner_id, project_id=project_id)
                        complete(node_id, output, fingerprint(kind, output, [])); progressed = True; continue
                    if kind == "refold_select":
                        from mn_molecular_design_studio import refold_selection

                        if not source.get("candidates_jsonl"):
                            raise ValueError("The connected prediction did not provide a collection of model structures.")
                        key = fingerprint(kind, {"implementation": file_digest(Path(refold_selection.__file__))},
                                          [source["fingerprint"]])
                        cached = read_json(cache_root / f"{key}.json").get("output") if reuse_completed else None
                        if cached and _cache_valid(cached):
                            complete(node_id, cached, key, "cached"); progressed = True; continue
                        rows, summary = refold_selection.select_best(_absolute_candidates(source))
                        target = source.get("target") or {}
                        if source.get("candidate_set_manifest"):
                            output = candidate_sets.write_collection(parent, node_id, rows, target)
                        else:
                            output = _local_source(parent, node_id, rows, target)
                        output["refold_selection"] = summary
                        complete(node_id, output, key); progressed = True; continue
                    if source.get("run_sources"):
                        from mn_molecular_design_studio.candidate_execution import policy as execution_policy
                        settings = execution_policy({**settings, "mode": "sharded", "placement": "auto"})
                    if ((kind in candidate_sets.KINDS and not source.get("run_sources"))
                            or (kind == "results" and not benchmark_results and source.get("candidate_set_manifest"))):
                        expected = {}
                        if kind == "candidate_analyzer":
                            for predictor_id in plan["incoming"][node_id]:
                                predictor = nodes[predictor_id]["data"]
                                if NODE_CATALOG[predictor["kind"]]["category"] != "Structure prediction":
                                    continue
                                predictor_status = node_states.get(predictor_id, {}).get("status")
                                expected[predictor.get("evidence_namespace", predictor_id)] = {
                                    "kind": predictor["kind"],
                                    "enabled": predictor.get("enabled", True),
                                    "retained": bool(predictor.get("retained_run_dir")),
                                    "status": "completed" if predictor_status == "cached" else predictor_status,
                                    "params": predictor["params"],
                                }
                        handoff_revision = {}
                        if kind == "results" and len(upstream) > 1:
                            handoff_revision["results_collection_version"] = 2
                        if kind == "complex_analysis":
                            from mn_molecular_design_studio import complex_analysis_handoff
                            handoff_revision["handoff_digest"] = file_digest(Path(complex_analysis_handoff.__file__))
                        interop_digest = {}
                        if kind == "candidate_merge" and params.get("data_handler") == "chaperone":
                            from mn_molecular_design_studio import chaperone_adapter
                            interop_digest["chaperone_adapter_digest"] = file_digest(Path(chaperone_adapter.__file__))
                            worker_config = chaperone_adapter.worker_configuration()
                            worker = worker_config["python"]
                            interop_digest["chaperone_worker"] = worker
                            interop_digest["chaperone_source_revision"] = worker_config["source_revision"]
                            if worker:
                                try:
                                    version = subprocess.run([worker, "--version"], capture_output=True,
                                                             text=True, timeout=5, check=False)
                                    interop_digest["chaperone_python_version"] = (version.stdout or version.stderr).strip()
                                except (OSError, subprocess.TimeoutExpired):
                                    interop_digest["chaperone_python_version"] = "unavailable"
                            for source_root, relative in (
                                (worker_config["source"], "chaperone/data/handler.py"),
                                (worker_config["source"], "chaperone/data/schema.py"),
                                (worker_config["source"], "chaperone/block_config/base.py"),
                                (worker_config["source"], "chaperone/block_config/inline.py"),
                                (worker_config["blocks"], "blocks/__init__.py"),
                                (worker_config["blocks"], "blocks/util_blocks/filter.py"),
                            ):
                                implementation = Path(source_root) / relative
                                if implementation.is_file():
                                    interop_digest[f"chaperone:{relative}"] = file_digest(implementation)
                        key = fingerprint(kind, {**params, "adapter_digest": file_digest(Path(candidate_sets.__file__)), **handoff_revision, **interop_digest,
                                                 "expected_predictors": expected}, [o["fingerprint"] for o in upstream])
                        cached = read_json(cache_root / f"{key}.json").get("output") if reuse_completed else None
                        if cached and _cache_valid(cached):
                            complete(node_id, cached, key, "cached"); progressed = True; continue
                        sources = list(zip(parents, upstream))
                        if kind == "candidate_merge":
                            output = candidate_sets.merge(parent, node_id, sources, params)
                        elif kind == "shared_filter":
                            output = candidate_sets.shared_filter(parent, node_id, source, params)
                        elif kind == "candidate_analyzer":
                            output = candidate_sets.analyze(parent, node_id,
                                _candidate_sources_with_target_identity(sources), params, expected)
                        elif kind == "candidate_rank":
                            output = candidate_sets.rank(parent, node_id, source, params)
                        elif kind == "complex_analysis":
                            from mn_molecular_design_studio.complex_analysis_handoff import build_collection
                            output = build_collection(parent, node_id, source, params)
                        else:
                            rows = (row for branch in upstream for row in candidate_sets.iter_candidates(branch, review=True))
                            output = candidate_sets.write_collection(parent, node_id, rows, source["target"])
                        complete(node_id, output, key); progressed = True; continue
                    if NODE_CATALOG[kind]['category'] == 'Sequence design' and source.get("candidate_set_manifest"):
                        original_source = source
                        source = candidate_sets.sequence_inputs(parent, node_id, source, params)
                        if source.get("candidate_count") == 0:
                            key = fingerprint(kind, {**params, "preserve_native_sequences": True,
                                "adapter_digest": file_digest(Path(candidate_sets.__file__))}, [o["fingerprint"] for o in upstream])
                            cached = read_json(cache_root / f"{key}.json").get("output") if reuse_completed else None
                            output = cached if cached and _cache_valid(cached) else candidate_sets.write_collection(parent, node_id + "_preserved", candidate_sets.iter_candidates(original_source), source["target"])
                            complete(node_id, output, key, "cached" if output is cached else "completed"); progressed = True; continue
                    if (NODE_CATALOG[kind]["category"] == "Structure prediction"
                            and source.get("candidate_set_manifest") and kind not in pipeline_tile_workflows.TILES):
                        prediction_source = candidate_sets.prediction_inputs(parent, node_id, source)
                        if prediction_source is not source:
                            source = prediction_source
                            handoff_sources[node_id] = source
                    if (source.get("candidate_set_manifest") or source.get("refold_selection")) and source.get("candidate_count") == 0:
                        key = fingerprint(kind, {**params, "empty_collection": True}, [o["fingerprint"] for o in upstream])
                        output = candidate_sets.write_collection(parent, node_id + "_empty", [], source["target"])
                        if settings["mode"] == "sharded":
                            current.update(batches=[], candidate_progress=candidate_execution.progress([]))
                        complete(node_id, output, key, "skipped"); progressed = True; continue
                    if kind in {"ligandmpnn", "foundry_mpnn", "sabr", "abmpnn"} and len(upstream) > 1 and not source.get("run_sources"):
                        merged_rows = []
                        merged_target = next((item.get("target") for item in upstream if item.get("target")), {})
                        for source_id, output in zip(parents, upstream):
                            for row in _absolute_candidates(output):
                                candidate = copy.deepcopy(row)
                                original_id = str(candidate.get("candidate_id") or "candidate")
                                candidate["candidate_id"] = f"{source_id}:{original_id}"
                                raw = dict(candidate.get("raw_metadata") or {})
                                raw["pipeline_generator_node"] = source_id
                                raw["pipeline_original_candidate_id"] = original_id
                                candidate["raw_metadata"] = raw
                                merged_rows.append(candidate)
                        source = _local_source(parent, f"{node_id}_fan_in", merged_rows, merged_target)
                    reference_query = params.get("pharmacophore_query")
                    comparison_target = source.get("target") or {}
                    if kind == "docked_pose_assess" and reference_query and comparison_target.get("receptor_sha256"):
                        from mn_molecular_design_studio.cluster.candidate_batches import actor
                        from mn_molecular_design_studio.pose_comparison_reference import prepare_reference

                        user = actor(owner_id, project_id, allow_development=bool(
                            read_json(parent / "metadata.json").get("studio_development_mode")))
                        reference = prepare_reference(parent / "artifacts" / "pose_controls" / node_id,
                                                      _path(reference_query), comparison_target, params, user,
                                                      project_id=project_id)
                        if reference:
                            query_path, control = reference
                            params = {**params, "pharmacophore_query": str(query_path)}
                            current["comparison_reference_sha256"] = control["effective_query_sha256"]
                    key_params = copy.deepcopy(params)
                    if current.get("comparison_reference_sha256"):
                        key_params["comparison_reference_sha256"] = current["comparison_reference_sha256"]
                    chaperone_handoff_enabled = False
                    if (source.get("candidates_jsonl") and NODE_CATALOG[kind].get("workflow")
                            and NODE_CATALOG[kind]["category"] in {"Sequence design", "Structure prediction", "Analysis"}):
                        from mn_molecular_design_studio import chaperone_adapter
                        worker_config = chaperone_adapter.worker_configuration()
                        worker = worker_config.get("python")
                        if worker:
                            chaperone_handoff_enabled = True
                            key_params["chaperone_handoff"] = {
                                "adapter_digest": file_digest(Path(chaperone_adapter.__file__)),
                                "handler": "PipelineDataHandler",
                                "worker": worker,
                                "source_revision": worker_config.get("source_revision", ""),
                            }
                            if source.get("complex_analysis_handoff"):
                                key_params["chaperone_handoff"]["review_adapter_digest"] = file_digest(
                                    Path(candidate_sets.__file__)
                                )
                    if node["data"].get("evidence_namespace"):
                        key_params["evidence_namespace"] = node["data"]["evidence_namespace"]
                    if kind == "md_analysis" and source.get("md_sources"):
                        settings = candidate_execution.node_policy(graph, {"kind": "md_analysis"})
                    if settings["mode"] != "native" or kind == "md_analysis" and source.get("md_sources"):
                        key_params["candidate_execution"] = settings
                    if (kind in {"filter", "results", "ipsae", "rosetta_metrics", "shared_filter", "candidate_analyzer", "candidate_rank"}
                            or NODE_CATALOG[kind]["workflow"] and NODE_CATALOG[kind]["workflow"].startswith("analysis.")):
                        from mn_molecular_design_studio import cofolding_results, output_vocabulary, candidate_selection, measurement_status
                        key_params["scientific_results_revision"] = [file_digest(Path(module.__file__)) for module in
                            (output_vocabulary, candidate_selection, measurement_status, cofolding_results)]
                    if kind in {"target", "complexa_generator"} and params.get("target_pdb"):
                        target_path = _path(params["target_pdb"])
                        key_params["structure_digest"] = file_digest(target_path)
                    target_numbering = None
                    target_numbering_issue = ""
                    if kind == "target" and params.get("target_source_structure_id") and params.get("target_input") != "idr":
                        from mn_molecular_design_studio.target_residue_numbering_database import numbering_for_graph_target

                        try:
                            target_numbering = numbering_for_graph_target(
                                owner_id, params["target_source_structure_id"], target_path,
                                re.split(r"[\s,;]+", params["target_chains"].strip()),
                            )
                        except (OSError, RuntimeError, ValueError) as exc:
                            target_numbering_issue = str(exc)
                        if target_numbering:
                            key_params["target_numbering"] = candidate_sets.identity(target_numbering)
                    if kind == "cofold_input":
                        from mn_molecular_design_studio.pipeline_molecule_inputs import molecular_task

                        task = molecular_task(params, source["workflow_inputs"], resolve_path=_path)
                        for field in ("target_pdb", "compound_set_file", "sequence_file"):
                            if task.get(field):
                                key_params[f"{field}_digest"] = file_digest(Path(task[field]))
                    if kind == "structure_set_input":
                        from mn_molecular_design_studio.pipeline_molecule_inputs import structure_collection

                        structure_paths = structure_collection(params["structure_paths"], require_files=True)
                        key_params["structure_digests"] = [file_digest(Path(path)) for path in structure_paths]
                    if kind == "compound_set_input":
                        key_params["compound_set_digest"] = file_digest(_path(params["compound_set_file"]))
                    if kind == "ligand_sdf_input":
                        ligand_path = _path(params["ligand_sdf"])
                        key_params["ligand_digest"] = file_digest(ligand_path)
                    if kind in {"design_source","generation_source","backbone_source","molecule_source","project_design_source"}:
                        loader=(source_molecule_selection if kind == 'molecule_source' else source_project_designs if kind == 'project_design_source' else source_generations if kind in {'generation_source','backbone_source'} else source_designs)
                        extra={'stage':'generation.backbone' if kind=='backbone_source' else 'generation.backbone_sequence'} if kind in {'generation_source','backbone_source'} else {}
                        if kind == 'project_design_source':
                            extra['include_complex_results'] = params.get('source_scope') == 'complex_results'
                        source_dir, _ = loader(params["source_run_dir"], project_id, params.get("selected_candidate_ids"),**extra)
                        key_params["source_digest"] = file_digest(source_dir / "artifacts/normalized_candidates/candidates.jsonl")
                        from mn_molecular_design_studio.cache_provenance import referenced_files
                        key_params["source_artifact_contents"] = referenced_files(_absolute_candidates({
                            "run_dir": str(source_dir), "candidates_jsonl": str(source_dir / "artifacts/normalized_candidates/candidates.jsonl")}), base=source_dir)
                        if kind == "project_design_source":
                            from mn_molecular_design_studio import mimosa_motif
                            key_params["mimosa_motif_adapter_digest"] = file_digest(Path(mimosa_motif.__file__))
                    if kind=='complexa_generator':
                        from mn_molecular_design_studio import complexa_input, complexa_container
                        key_params['input_adapter_digest']=file_digest(Path(complexa_input.__file__))
                        key_params['container_adapter_digest']=file_digest(Path(complexa_container.__file__))
                    from mn_molecular_design_studio import generator_input
                    from mn_molecular_design_studio import inverse_folding_input
                    if kind in inverse_folding_input.ENGINES:
                        from mn_molecular_design_studio.engine.workflow_engine.workflows import inverse_folding
                        key_params["input_adapter_digest"] = file_digest(Path(inverse_folding_input.__file__))
                        key_params["container_adapter_digest"] = file_digest(inverse_folding.NATIVE)
                    if kind in generator_input.ENGINES:
                        key_params['input_adapter_digest']=file_digest(Path(generator_input.__file__))
                        for key in ('target_pdb','scaffold_pdb','scaffold_ss_file','scaffold_adj_file','target_ss_file','target_adj_file'):
                            if params.get(key):key_params[key+'_digest']=file_digest(_path(params[key]))
                    elif kind == "peptide_trap":
                        from mn_molecular_design_studio import peptide_trap_input
                        from mn_molecular_design_studio.binder_pipeline import sequence_template_parameters
                        from mn_molecular_design_studio.engine.workflow_engine.workflows import peptide_trap
                        prepared = peptide_trap_input.prepare_request(sequence_template_parameters(params, source.get("target") or {}))
                        key_params["input_adapter_digest"] = file_digest(Path(peptide_trap_input.__file__))
                        key_params["workflow_adapter_digest"] = file_digest(Path(peptide_trap.__file__))
                        key_params["template_digests"] = [file_digest(peptide_trap_input.template_path(key)) for key in prepared["scaffold_ids"]]
                        key_params["native_protocol_digest"] = file_digest(peptide_trap_input.library_root() / "source/design_after_seqthread.xml")
                        key_params["container_adapter_digest"] = file_digest(Path(__file__).parents[1] / "tools/peptide_trap_runtime.py")
                    elif kind == "kejia_idr":
                        from mn_molecular_design_studio import kejia_idr_input
                        from mn_molecular_design_studio.binder_pipeline import sequence_template_parameters
                        key_params["input_adapter_digest"] = file_digest(Path(kejia_idr_input.__file__))
                        key_params["source_revision"] = kejia_idr_input.SOURCE_REVISION
                        prepared = kejia_idr_input.prepare_request(sequence_template_parameters(params, source.get("target") or {}))
                        key_params["template_digests"] = [file_digest(Path(row["path"])) for row in prepared["templates"]]
                        key_params["container_adapter_digest"] = file_digest(Path(__file__).parents[1] / "tools/kejia_idr_threading.py")
                    elif kind == "rfdiffusion_beta_pairing":
                        from mn_molecular_design_studio import rfdiffusion_beta_pairing_input
                        key_params["input_adapter_digest"] = file_digest(Path(rfdiffusion_beta_pairing_input.__file__))
                        if params.get("target_pdb"):
                            key_params["target_pdb_digest"] = file_digest(_path(params["target_pdb"]))
                    elif kind == "sabr":
                        from mn_molecular_design_studio import sabr_runtime
                        key_params["implementation_digest"] = file_digest(Path(sabr_runtime.__file__))
                    elif kind == "abmpnn":
                        from mn_molecular_design_studio import mpnn_input
                        from mn_molecular_design_studio import mimosa_motif
                        key_params["checkpoint_digest"] = file_digest(mpnn_input.checkpoint("ab_mpnn"))
                        key_params["mimosa_motif_adapter_digest"] = file_digest(Path(mimosa_motif.__file__))
                    if kind in {'ligandmpnn', 'foundry_mpnn', 'abmpnn'}:
                        from mn_molecular_design_studio import ligandmpnn_batching
                        from mn_molecular_design_studio.engine.workflow_engine.workflows import sequence_design
                        key_params['native_sequence_adapter_digest'] = file_digest(Path(sequence_design.__file__))
                        key_params['native_batch_adapter_digest'] = file_digest(Path(ligandmpnn_batching.__file__))
                    if kind in {"af2", "boltz2"}:
                        from mn_molecular_design_studio import prediction_configuration
                        key_params["prediction_configuration_digest"] = file_digest(Path(prediction_configuration.__file__))
                        if kind == "af2":
                            from mn_molecular_design_studio.engine.workflow_engine.workflows.refolding import AF2_BINDER_EVAL
                            key_params["native_runner_digest"] = file_digest(AF2_BINDER_EVAL)
                    if NODE_CATALOG[kind]["workflow"]:
                        from mn_molecular_design_studio.engine.workflow_engine.services.workflow_automation import WORKFLOWS, _get_function
                        specification_source = source
                        if kind == "md_analysis" and source.get("md_sources"):
                            # The upstream collection fingerprints every file pair. A
                            # scalar request resolves the shared workflow specification.
                            specification_source = source["md_sources"][0]
                        if kind in OPTIMIZED_PREDICTION_NODE_ENGINES and settings["mode"] == "sharded" and source.get("candidates_jsonl"):
                            # The input collection is already fingerprinted. A sample is
                            # enough to resolve engine defaults without building an oversized request.
                            specification_source = {**source, "prediction_task_preview": True}
                        effective_request = node_request(kind, params, specification_source, "cache-specification")
                        implementation = _get_function(WORKFLOWS[effective_request["workflow"]])
                        key_params["implementation_digest"] = file_digest(Path(inspect.getfile(implementation)))
                        from mn_molecular_design_studio.cache_provenance import execution_identity
                        effective = effective_request["parameters"]
                        identity_key = json.dumps([kind, params], sort_keys=True)
                        if identity_key not in runtime_identities:
                            runtime_identities[identity_key] = execution_identity(kind, effective, effective_request["workflow"])
                        key_params["runtime_identity"] = runtime_identities[identity_key]
                        # Cache the effective request, excluding run-local transport
                        # paths whose scientific contents are covered by upstream keys.
                        transport_fields = {"source_run_dir", "candidates_jsonl", "job_name", "campaign_name",
                                            "target_pdb", "target_structure"}
                        structure_source = source.get("workflow_inputs", {}).get("structures") or source
                        connected_paths = structure_source.get("structure_paths") or []
                        if connected_paths:
                            transport_fields.update({"structure_paths", "input_files"})
                        effective_key = {k: v for k, v in effective.items() if k not in transport_fields}
                        if effective_request["workflow"] == "refolding.af2_initial_guess_input" and effective_key.get("batch_inputs"):
                            effective_key["batch_inputs"] = [
                                {k: v for k, v in row.items() if k != "target_pdb"} for row in effective_key["batch_inputs"]
                            ]
                        if specification_source is not source:
                            effective_key.pop("tasks", None)
                        key_params["effective_parameters"] = effective_key
                        if kind in pipeline_tile_workflows.TILES:
                            digests = pipeline_tile_workflows.input_digests(effective, parent)
                            key_params["tool_input_contents"] = {path: digest for path, digest in digests.items()
                                                                 if path not in connected_paths}
                        if "seed" in effective:
                            seed_key = fingerprint(kind, key_params, [o["fingerprint"] for o in upstream])
                            seed_file = cache_root / (seed_key + ".seed.json")
                            resolved_seed = current.get("resolved_seed") or effective.get("seed")
                            if not resolved_seed:
                                resolved_seed = (read_json(seed_file).get("seed") if reuse_completed else None) or secrets.randbelow(2147483646) + 1
                            current["resolved_seed"] = resolved_seed
                            if reuse_completed:
                                write_json(seed_file, {"seed": resolved_seed})
                            if kind in pipeline_tile_workflows.TILES:
                                params = {**params, "workflow_parameters": {**params["workflow_parameters"], "seed": resolved_seed}}
                            else:
                                params = {**params, "seed": resolved_seed}
                            key_params["effective_parameters"]["seed"] = resolved_seed
                        current["execution_specification"] = key_params
                    key = fingerprint(kind, key_params, [o["fingerprint"] for o in upstream])
                    if chaperone_handoff_enabled:
                        cached_handoff = (read_json(cache_root / f"{key}.json").get("output")
                                          if reuse_completed and not current.get("batches") else None)
                        if not (cached_handoff and _cache_valid(cached_handoff)):
                            adapted_source = _prepare_handoff(active_handoffs, parent, node_id, key, source)
                            if adapted_source is not None:
                                workflow_inputs = source.get("workflow_inputs", {})
                                if "candidates" in workflow_inputs:
                                    adapted_source = {**adapted_source, "workflow_inputs": {
                                        **workflow_inputs, "candidates": adapted_source,
                                    }}
                                source = adapted_source
                                handoff_sources[node_id] = source
                    native_invocation = (graph.get('workflow_mode') and settings['placement'] != 'local'
                        and not (settings['mode'] == 'sharded' and candidate_execution.supports(kind, source))
                        and NODE_CATALOG[kind]['category'] in {'Design engine', 'Design pipeline'}
                        and not (shared_campaign and shared_campaign.get('objective_type') in {'accepted', 'time'}
                                 and node_id in shared_campaign.get('generator_nodes', []))
                        and not params.get('distributed_campaign'))
                    md_batch = kind == "md_analysis" and bool(source.get("md_sources"))
                    if native_invocation or md_batch or settings['mode'] == 'sharded' and candidate_execution.supports(kind, source):
                        cached = read_json(cache_root / f'{key}.json').get('output') if reuse_completed and not current.get('batches') else None
                        if cached and _cache_valid(cached):
                            complete(node_id, cached, key, 'cached')
                            progressed = True
                            continue
                        if current.get('batches') and current.get('fingerprint') != key:
                            raise ValueError('Batch inputs changed during execution. Submit a new pipeline.')
                        import sys
                        result = candidate_execution.tick(parent, {**node, 'native_invocation': bool(native_invocation)}, current, source, params, key, settings,
                            graph=sys.modules[__name__], owner_id=owner_id, project_id=project_id,
                            gpu_device=gpu_device, persist=persist,
                            shared_campaign_ledger=(shared_ledger if shared_ledger and shared_campaign.get('objective_type') == 'generated'
                                and node_id in shared_campaign.get('generator_nodes', []) else None),
                            generator_node=node_id)
                        if result:
                            output, batch_status = result
                            complete(node_id, output, key, batch_status)
                            progressed = True
                        continue
                    if current.get("job_run_dir") and (current.get("fingerprint") != key or current.get("output") and not _cache_valid(current["output"])):
                        previous = {k: current.get(k) for k in ("job_run_dir", "fingerprint", "status", "resolved_seed")}
                        current.setdefault("superseded_attempts", []).append(previous)
                        child = Path(current.pop("job_run_dir"))
                        if read_json(child / "metadata.json").get("status") not in {"completed", "failed", "cancelled"}:
                            from mn_molecular_design_studio.engine.workflow_engine.core.jobs import stop_job
                            stop_job(child, "Pipeline scientific inputs changed; superseded by a fresh execution")
                        current.update(status="pending")
                        current.pop("output", None)
                    if current.get("job_run_dir"):
                        child = Path(current["job_run_dir"])
                        metadata = read_json(child / "metadata.json")
                        current["status"] = str(metadata.get("status") or "queued")
                        current["job_code"] = metadata.get("job_code")
                        child_result = read_json(child / "result.json")
                        is_analysis_node = (
                            NODE_CATALOG[kind]["category"] == "Analysis"
                            and bool(NODE_CATALOG[kind].get("workflow"))
                        )
                        if is_analysis_node and current["status"] in {"completed", "failed"} and isinstance(child_result.get("outputs", {}).get("tool_status"), dict):
                            output = _child_analysis_output(child, source.get("target", {}))
                            step_status = "completed" if output["analysis_run"]["success"] else "failed"
                            complete(node_id, output, key, step_status)
                            if step_status == "failed":
                                node_states[node_id]["error"] = "One or more surface-analysis methods failed; partial results are available."
                                persist()
                            progressed=True
                        elif current["status"] == "completed" and child_result.get("success") is True:
                            if kind in pipeline_tile_workflows.TILES:
                                complete(node_id, _tile_output(kind, child, source.get("target", {}),
                                                               owner_id=owner_id, project_id=project_id), key)
                                progressed = True
                            elif kind == "md_analysis":
                                from mn_molecular_design_studio.md_pipeline import analysis_output
                                complete(node_id, analysis_output(child), key)
                                progressed = True
                            elif is_analysis_node and (child / "artifacts/normalized_candidates/candidates.jsonl").is_file():
                                # Candidate-aware QC (Biotite, clustering, PLIP)
                                # publishes measurements, not surface tool_status.
                                complete(node_id, _child_analysis_output(child, source.get("target", {})), key)
                                progressed = True
                            elif is_analysis_node:
                                current.update(status="failed", error="The surface-analysis job completed without reporting method results.")
                                persist();progressed=True
                            else:
                                output = _child_output(child, source.get("target", {}))
                                if NODE_CATALOG[kind]["category"] == "Structure prediction":
                                    output = _attach_refold_input_references(output, source, parent, node_id)
                                complete(node_id, output, key); progressed=True
                        elif current["status"] == "failed" and child_result.get("scientific_status") == "failed" and (child / "artifacts/normalized_candidates/candidates.jsonl").is_file():
                            output = _child_output(child, source.get("target", {}))
                            complete(node_id, output, key, "failed")
                            node_states[node_id]["error"] = "No valid required measurements; per-candidate causes are retained."
                            persist(); progressed = True
                        elif current["status"] in {"failed", "cancelled"}:
                            shared_job_id = current.pop('shared_job_id', None)
                            if shared_ledger and shared_job_id:
                                shared_ledger.finish_job(shared_job_id, 'failed')
                            current.update(status="failed", error=f"Child job {current.get('job_code') or child.name} did not complete successfully.");persist();progressed=True
                        continue
                    cached = read_json(cache_root / f"{key}.json").get("output") if reuse_completed else None
                    if cached and not params.get("attach_surface_predictions") and not benchmark_results and _cache_valid(cached):
                        # Completed prediction outputs already include the refold input and native execution provenance.
                        complete(node_id, cached, key, "cached");progressed=True;continue
                    if kind == "target":
                        chains = [x for x in re.split(r"[\s,;]+", params["target_chains"]) if x]
                        if not chains:
                            raise ValueError("Select at least one target chain.")
                        target_dir = parent / "artifacts" / "pipeline_inputs" / node_id
                        file_id = "target-" + key_params["structure_digest"][:16]
                        is_idr = params.get("target_input") == "idr"
                        staged_target = (target_dir / file_id / "idr_sequence_carrier.cif" if is_idr
                                         else target_dir / (file_id + target_path.suffix))
                        staged_target.parent.mkdir(parents=True, exist_ok=True)
                        if not staged_target.exists():
                            shutil.copy2(target_path, staged_target)
                        output = {"target": {"target_pdb": str(staged_target), "target_chains": chains,
                                             "hotspots": params["hotspots"], "coldspots": params.get("coldspots", ""),
                                             "target_type": params.get("target_type", "auto")}}
                        if params.get("target_source_structure_id"):
                            output["target"].update(
                                target_source_structure_id=params["target_source_structure_id"],
                                target_source_molecule_id=params.get("target_source_molecule_id", ""),
                            )
                        if target_numbering:
                            output["target"]["target_residue_numbering"] = target_numbering
                        if target_numbering_issue:
                            output["target"]["target_numbering_issue"] = target_numbering_issue
                        target_label = node["data"]["label"]
                        if target_label != NODE_CATALOG["target"]["label"]:
                            output["target"]["target_name"] = target_label
                        if is_idr:
                            from mn_molecular_design_studio.binder_pipeline import write_idr_fasta

                            output["target"].update(target_type="fasta_idr", target_sequence=params["target_sequence"])
                            output["target"]["target_fasta"] = write_idr_fasta(params["target_sequence"], staged_target.parent)
                        if any(n["data"]["kind"] in candidate_sets.KINDS for n in nodes.values()):
                            output["target"]["identity"] = candidate_sets.target_identity(output["target"])
                        complete(node_id, output, key);progressed=True;continue
                    if kind == "compound_set_input":
                        compound_path = _path(params["compound_set_file"])
                        staged = parent / "artifacts" / "pipeline_inputs" / node_id / f"{key_params['compound_set_digest']}.json"
                        staged.parent.mkdir(parents=True, exist_ok=True)
                        if not staged.exists():
                            shutil.copy2(compound_path, staged)
                        complete(node_id, {"tile_artifact": {"path": str(staged)}}, key)
                        progressed = True
                        continue
                    if kind == "ligand_sdf_input":
                        from mn_molecular_design_studio.engine.workflow_engine.workflows.ligand_tools import validate_ligand_sdf

                        validate_ligand_sdf(ligand_path)
                        staged = parent / "artifacts" / "pipeline_inputs" / node_id / ("ligand-" + key_params["ligand_digest"][:16] + ".sdf")
                        staged.parent.mkdir(parents=True, exist_ok=True)
                        if not staged.exists():
                            shutil.copy2(ligand_path, staged)
                        complete(node_id, {"tile_artifact": {"path": str(staged)}}, key)
                        progressed = True
                        continue
                    if kind == "sequence_set_input":
                        from mn_molecular_design_studio.pipeline_molecule_inputs import sequence_collection

                        complete(node_id, {"sequence_set": sequence_collection(params["sequences"])}, key)
                        progressed = True
                        continue
                    if kind == "structure_set_input":
                        staged_paths = []
                        for index, (path, digest) in enumerate(zip(structure_paths, key_params["structure_digests"], strict=True)):
                            staged = parent / "artifacts" / "pipeline_inputs" / node_id / f"{index}-{digest[:16]}" / Path(path).name
                            staged.parent.mkdir(parents=True, exist_ok=True)
                            if not staged.exists():
                                shutil.copy2(path, staged)
                            staged_paths.append(str(staged))
                        complete(node_id, {"structure_paths": staged_paths}, key)
                        progressed = True
                        continue
                    if kind == "cofold_input":
                        complete(node_id, {"molecule_task": task}, key)
                        progressed = True
                        continue
                    if kind == "binder_context":
                        target = copy.deepcopy(source.get("target") or {})
                        if not target.get("target_pdb") or not target.get("target_chains"):
                            raise ValueError("Interface Constraints needs a connected Target Structure with selected chains.")
                        from mn_molecular_design_studio.binder_pipeline import effective_interface_constraints

                        target.update(effective_interface_constraints(params, target))
                        complete(node_id, {"target": target}, key);progressed=True;continue
                    if kind in {"design_source","generation_source","backbone_source","molecule_source","project_design_source"}:
                        loader=(source_molecule_selection if kind == 'molecule_source' else source_project_designs if kind == 'project_design_source' else source_generations if kind in {'generation_source','backbone_source'} else source_designs)
                        extra={'stage':'generation.backbone' if kind=='backbone_source' else 'generation.backbone_sequence'} if kind in {'generation_source','backbone_source'} else {}
                        if kind == 'project_design_source':
                            extra['include_complex_results'] = params.get('source_scope') == 'complex_results'
                        source_dir, selected = loader(params["source_run_dir"], project_id, params.get("selected_candidate_ids"),**extra)
                        all_rows = _absolute_candidates({"run_dir": str(source_dir), "candidates_jsonl": str(source_dir / "artifacts/normalized_candidates/candidates.jsonl")})
                        selected_rows = _selected_source_rows(kind, selected, all_rows)
                        if kind in {'generation_source','backbone_source'}:
                            source_input = read_json(source_dir/'input.json')
                            source_params = source_input.get('params', {}) if isinstance(source_input.get('params'), dict) else {}
                            source_inputs = source_input.get('inputs', {}) if isinstance(source_input.get('inputs'), dict) else {}
                            target_inputs = dict(source_inputs)
                            if not target_inputs.get('target_pdb'):
                                target_inputs['target_pdb'] = target_inputs.get('target_structure')
                            target = _generation_target({**target_inputs, **source_params})
                            # Candidate paths have already been resolved relative to the
                            # source run, so prefer them over external/original upload paths.
                            candidate_target = next((row.get('target_pdb') for row in all_rows if row.get('target_pdb')), None)
                            if candidate_target:
                                target['target_pdb'] = candidate_target
                            elif target.get('target_pdb'):
                                resolved_target = resolve_stored_path(target['target_pdb'], run_dir=source_dir)
                                if resolved_target:
                                    target['target_pdb'] = str(resolved_target)
                            if not target.get('target_chains'):
                                target['target_chains'] = next((row.get('target_chains') for row in all_rows if row.get('target_chains')), [])
                            if not target.get('hotspots'):
                                target['hotspots'] = next((row.get('hotspots') for row in all_rows if row.get('hotspots')), [])
                        elif kind == 'project_design_source':
                            first = selected_rows[0] if selected_rows else {}
                            target = {
                                "target_pdb": first.get("target_pdb") or first.get("complex_pdb") or "",
                                "target_chains": first.get("target_chains") or [],
                                "hotspots": first.get("hotspots", ""),
                                "target_type": (first.get("raw_metadata") or {}).get("target_type"),
                            }
                        else:
                            target = {}
                        output = _local_source(parent, node_id, selected_rows, target)
                        output.update(source_run_id=source_dir.name, source_run_dir=str(source_dir),
                            source_provenance={"run_dir": str(source_dir), "run_id": source_dir.name,
                                "task_group": source_dir.parent.name, "input": read_json(source_dir / "input.json"),
                                "metadata": read_json(source_dir / "metadata.json")})
                        complete(node_id, output, key);progressed=True;continue
                    if kind in {"filter", "results"}:
                        rows = []
                        analysis_runs = []
                        benchmark_sources = {}
                        for source_id, output in zip(parents, upstream):
                            analysis_runs.extend(output.get("analysis_runs") or [])
                            if output.get("analysis_run"):
                                analysis_runs.append(output["analysis_run"])
                            review_source = output
                            if kind == "results" and output.get("review_candidates_jsonl"):
                                # Existing Results steps keep the full review table by default.
                                if not (params.get("selected_filter_rows_only") and nodes[source_id]["data"]["kind"] == "filter"):
                                    review_source = {**output, "candidates_jsonl": output["review_candidates_jsonl"]}
                            source_rows = _absolute_candidates(review_source) if review_source.get("candidates_jsonl") else []
                            if benchmark_results:
                                input_kind = nodes[source_id]["data"]["kind"]
                                benchmark_sources["prediction_af3_cuda" if input_kind == "refold_select" else input_kind] = source_rows
                                continue
                            for row in source_rows:
                                if kind == "results":
                                    row = _add_target_aligned_pose_rmsd(row, parent)
                                    row.setdefault("raw_metadata", {}).update(pipeline_source_node=source_id, pipeline_original_candidate_id=row["candidate_id"])
                                    row["candidate_id"] = f"{source_id}:{row['candidate_id']}"
                                rows.append(row)
                        if benchmark_results:
                            from mn_molecular_design_studio.benchmark_refolds import summarize, publish

                            rows, report = summarize(benchmark_sources)
                            benchmark_count = sum(bool(step["data"]["params"].get("publish_benchmark_refolds"))
                                                  for step in nodes.values())
                            report_name = "benchmark_features.csv" if benchmark_count == 1 else f"benchmark_features_{node_id}.csv"
                            features = parent / "artifacts" / report_name
                            report.to_csv(features, index=False)
                            current["benchmark_features"] = features.relative_to(parent).as_posix()
                            if not rows:
                                raise ValueError("No benchmark refolds were available. The feature table records every missing prediction.")
                            prediction = next((item for parent_id, item in zip(parents, upstream)
                                               if nodes[parent_id]["data"]["kind"] in {"prediction_af3_cuda", "refold_select"}), {})
                            current["benchmark_publication"] = publish(
                                parent, rows, benchmark_sources["molecule_source"], prediction.get("target") or {},
                                owner_id=owner_id, project_id=project_id, group_namespace=node_id if run_groups else "",
                            )
                        if kind == "filter":
                            from mn_molecular_design_studio.candidate_selection import evaluate_selection, selected_candidates, write_selection_artifacts, selection_policy
                            outcomes = evaluate_selection(rows, params)
                            policy = selection_policy(params)
                            filter_backend = None
                            if policy["rules"]:
                                try:
                                    from mn_molecular_design_studio.chaperone_adapter import apply_filter_block
                                    filter_backend = apply_filter_block(rows, params)
                                except Exception as exc:
                                    # Keep every Studio outcome and make the optional
                                    # Chaperone worker failure visible in its provenance.
                                    filter_backend = {"status": "error", "error": str(exc),
                                                      "implementation": "blocks.util_blocks.filter.FilterBlock"}
                            pass_ids = set(filter_backend.get("passed_candidate_ids", [])) if filter_backend and filter_backend.get("status") == "applied" else None
                            for row in outcomes:
                                decision = row["raw_metadata"]["selection"]
                                if filter_backend:
                                    decision["filter_backend"] = {key: copy.deepcopy(value) for key, value in filter_backend.items()
                                                                  if key not in {"passed_candidate_ids", "candidate_statuses"}}
                                if pass_ids is not None:
                                    rule_fields = [rule["field"] for rule in policy["rules"]]
                                    measurements = decision.get("measurements") or {}
                                    fully_measured = all(measurements.get(field, {}).get("status") == "valid" for field in rule_fields)
                                    if fully_measured:
                                        values = [measurements[rule["field"]]["value"] for rule in policy["rules"]]
                                        matches = []
                                        for rule, value in zip(policy["rules"], values):
                                            if rule["operator"] == "between":
                                                matches.append(float(rule["value"]) <= value <= float(rule.get("upper_value", rule.get("max_value"))))
                                            else:
                                                from mn_molecular_design_studio.candidate_selection import OPERATORS
                                                matches.append(OPERATORS[rule["operator"]](value, float(rule["value"])))
                                        studio_rule_pass = all(matches) if policy["rule_logic"] == "all" else any(matches)
                                        chaperone_pass = str(row["candidate_id"]) in pass_ids
                                        if studio_rule_pass != chaperone_pass:
                                            decision["status"] = "missing"
                                            decision["selected"] = False
                                            decision["reasons"].append("Chaperone FilterBlock and Studio metric evaluation disagreed; held unresolved.")
                                        else:
                                            decision["filter_backend_result"] = "passed" if chaperone_pass else "not_passed"
                            for row in outcomes:
                                decision = row["raw_metadata"]["selection"]
                                status = decision["status"]
                                if status == "pass" and decision.get("selected"):
                                    route = "out"
                                elif status in {"pass", "reject"}:
                                    route = "fail"
                                else:
                                    route = "unresolved"
                                decision["routed_to"] = route
                            selection_dir = parent / "artifacts/pipeline_nodes" / node_id / "artifacts/selection"
                            write_selection_artifacts(selection_dir, outcomes)
                            rows = selected_candidates(outcomes)
                            from mn_molecular_design_studio.pipeline_graph import filter_metric_options
                            available_metrics = filter_metric_options(graph, node_id, outcomes)
                        missing = sorted(set(current.get('missing_branches', [])) | {
                            missing for upstream_output in upstream for missing in upstream_output.get('partial_pool', {}).get('missing_branches', [])})
                        partial_batches = [upstream_output['candidate_execution'] for upstream_output in upstream
                                           if upstream_output.get('candidate_execution', {}).get('missing_batches')]
                        partial_batches.extend(record for upstream_output in upstream
                                               for record in upstream_output.get('partial_pool', {}).get('candidate_batches', []))
                        if missing or partial_batches:
                            for row in rows:
                                row.setdefault('raw_metadata', {})['partial_pool'] = dict(missing_branches=missing, candidate_batches=partial_batches)
                        output = _local_source(parent, node_id, rows, source.get("target"), analysis_runs if kind == "results" else [], final_evidence=kind == "results")
                        if kind == "results" and params.get("attach_surface_predictions"):
                            from mn_molecular_design_studio.dataset_surface_analysis import attach

                            output["dataset_surface_links"] = attach(parent, upstream, owner_id=owner_id, project_id=project_id)
                        if kind == "filter" and source.get("candidate_set_manifest"):
                            output = candidate_sets.write_collection(parent, node_id, rows, source["target"])
                        if missing or partial_batches:
                            output['partial_pool'] = dict(missing_branches=missing, candidate_batches=partial_batches)
                            current['partial'] = True
                        if kind == "filter":
                            all_candidates_path = str(selection_dir / "all_candidates.jsonl")
                            output["review_candidates_jsonl"] = all_candidates_path
                            output["available_filter_metrics"] = available_metrics
                            port_outputs = {}
                            for port in ("fail", "unresolved"):
                                branch_rows = [row for row in outcomes if row["raw_metadata"]["selection"]["routed_to"] == port]
                                branch_id = f"{node_id}_{port}"
                                branch = _local_source(parent, branch_id, branch_rows, source.get("target"))
                                if source.get("candidate_set_manifest"):
                                    branch = candidate_sets.write_collection(parent, branch_id, branch_rows, source["target"])
                                branch["route_port"] = port
                                branch["review_candidates_jsonl"] = branch["candidates_jsonl"]
                                port_outputs[port] = branch
                            output["port_outputs"] = port_outputs
                        complete(node_id, output, key);progressed=True;continue
                    if kind == "campaign_stop":
                        stop_contract = plan.get("campaign_stops", {}).get(node_id, {})
                        generator_node = stop_contract.get("generator_node")
                        generator_state = node_states.get(generator_node, {}) if generator_node else {}
                        campaign_run = str(generator_state.get("job_run_dir") or "")
                        summary = {}
                        if campaign_run:
                            try:
                                from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
                                campaign_path = resolve_stored_path(campaign_run, run_dir=parent, must_exist=True)
                                summary_path = campaign_path / "artifacts/distributed_campaign/summary.json" if campaign_path else None
                                raw_summary = read_json(summary_path) if summary_path else {}
                                summary_fields = (
                                    "campaign_id", "status", "objective_type", "objective_target", "objective_count",
                                    "accepted_target", "acceptance_level", "candidate_count", "materialized_candidate_count",
                                    "deferred_candidate_count", "generated_candidates", "validated_accepted_candidates",
                                    "rejected_candidates", "designs_authorized", "designs_started", "designs_completed",
                                    "execution_jobs_authorized", "execution_jobs_submitted", "execution_retries",
                                    "gpu_compute_seconds", "validation_acceptance", "counters", "termination_reason",
                                )
                                summary = {key: raw_summary[key] for key in summary_fields if key in raw_summary}
                            except (OSError, TypeError, ValueError):
                                summary = {}
                        stop_result = {
                            "controller": "existing_native_distributed_campaign",
                            "generator_node": generator_node,
                            "generator_tool": stop_contract.get("generator_tool"),
                            "passing_design_target": params["passing_design_target"],
                            "max_design_attempts": params["max_design_attempts"],
                            "designs_per_job": params["designs_per_job"],
                            "cpu_cores_per_job": params["cpu_cores_per_job"],
                            "max_concurrent_generation_jobs": params["max_concurrent_generation_jobs"],
                            "max_concurrent_validations": params["max_concurrent_validations"],
                            "workstation_selection": params["workstation_selection"],
                            "gpu_selection": params["gpu_selection"],
                            "unique_accepted": params["unique_accepted"],
                            "max_runtime_hours": params["max_runtime_hours"],
                            "deadline_at": params.get("deadline_at") or None,
                            "campaign_summary": summary,
                        }
                        output = copy.deepcopy(source)
                        output["campaign_stop"] = stop_result
                        current["campaign_stop"] = stop_result
                        complete(node_id, output, fingerprint(kind, {**params, "controller": stop_contract},
                                                               [o["fingerprint"] for o in upstream]))
                        progressed = True
                        continue
                    if kind == "sabr":
                        from mn_molecular_design_studio import sabr_runtime
                        from mn_molecular_design_studio.engine.workflow_engine.core.portable_paths import resolve_stored_path
                        rows = _absolute_candidates(source) if source.get("candidates_jsonl") else []
                        if not rows:
                            raise ValueError("SAbR needs at least one connected antibody design with a structure.")
                        for row in rows:
                            path_text = row.get("complex_pdb") or row.get("binder_pdb")
                            path = resolve_stored_path(path_text, run_dir=_path(source["run_dir"]), must_exist=True)
                            if path is None:
                                raise ValueError(f"SAbR could not locate a structure for {row.get('candidate_id', 'candidate')}.")
                            chains = [str(chain) for chain in row.get("binder_chains") or []]
                            if not chains:
                                raise ValueError(f"SAbR could not identify the antibody chain for {row.get('candidate_id', 'candidate')}.")
                            annotation = sabr_runtime.annotate_file(
                                path, chains, chain_type=params.get("chain_type", "auto"),
                                noise_level=float(params.get("noise_level", 0.0)),
                                mode=params.get("mode", "sabr"), scheme="imgt",
                            )
                            residues_by_region = {region: [] for region in sabr_runtime.CDR_NAMES}
                            for chain_data in annotation["chains"].values():
                                for region, labels in chain_data["cdr_residues"].items():
                                    residues_by_region[region].extend(labels)
                            raw = dict(row.get("raw_metadata") or {})
                            raw["sabr_cdr_selection"] = {
                                "chain_ids": chains,
                                "regions": list(sabr_runtime.CDR_NAMES),
                                "residues_by_region": residues_by_region,
                                "chain_type": params.get("chain_type", "auto"),
                                "mode": params.get("mode", "sabr"),
                                "noise_level": float(params.get("noise_level", 0.0)),
                                "scheme": "imgt",
                            }
                            raw["sabr_annotation"] = annotation
                            row["raw_metadata"] = raw
                        complete(node_id, _local_source(parent, node_id, rows, source.get("target")), key)
                        progressed = True
                        continue
                    if source.get("candidates_jsonl") and not source.get("candidate_count"):
                        complete(node_id, _local_source(parent, node_id, [], source.get("target")), key, "skipped");progressed=True;continue
                    numbering = source.get("target", {}).get("target_residue_numbering")
                    if numbering and source.get("candidates_jsonl") and NODE_CATALOG[kind]["category"] == "Analysis":
                        # Analysts consume the saved collection path directly.
                        # Materialize the verified candidate maps before staging the child.
                        numbered = _local_source(parent, node_id + "_numbered_input",
                                                 _absolute_candidates(source), source["target"])
                        source = {**source, **numbered}
                    request = node_request(kind, params, source, f"{pipeline_name} · {node['data']['label']}")
                    if NODE_CATALOG[kind]["category"] == "Analysis" and source.get("candidate_set_manifest"):
                        request["database_collection_policy"] = "none"
                    if (shared_campaign and shared_campaign.get('objective_type') in {'accepted', 'time'}
                            and node_id in shared_campaign["generator_nodes"]):
                        from mn_molecular_design_studio.workflow_modes import capability
                        route = capability(kind)
                        campaign = copy.deepcopy(request.get("parameters", {}).get("distributed_campaign") or {})
                        limit = shared_campaign.get("generator_limits", {}).get(node_id, {})
                        campaign.update({
                            "enabled": True,
                            "generator_id": route.get('tool'),
                            "workstation_selection": shared_campaign.get("workstation_selection", "auto"),
                            "objective_type": shared_campaign["objective_type"],
                            "unique_accepted": shared_campaign["objective_type"] == "accepted",
                            "acceptance_level": "validated",
                            "accepted_target": (int(limit.get('target_count', shared_campaign["accepted_target"]))
                                                if shared_campaign["objective_type"] == "accepted" else None),
                            "max_attempts": int(limit.get("max_attempts", shared_campaign["max_attempts"])),
                            "max_concurrent_generation_jobs": int(limit.get(
                                "max_concurrent_generation_jobs", shared_campaign["max_concurrent_generation_jobs"],
                            )),
                            "max_concurrent_validations": shared_campaign["max_concurrent_validations"],
                            "validation_stages": copy.deepcopy(shared_campaign["validation_stages"]),
                            "_shared_objective": {"ledger_path": str(shared_ledger_path), "generator_node": node_id},
                        })
                        for field in ("max_runtime_seconds", "deadline_at", "max_compute_seconds"):
                            campaign.pop(field, None)
                        # The shared ledger owns the timer start and deadline.
                        # Children use that absolute stop time, including recovery.
                        from mn_molecular_design_studio.campaign_objectives import timestamp
                        from datetime import timedelta
                        deadline = shared_campaign.get("deadline_at")
                        if shared_campaign.get("max_runtime_seconds"):
                            duration_end = timestamp(shared_ledger.snapshot()["created_at"]) + timedelta(seconds=shared_campaign["max_runtime_seconds"])
                            deadline = min(timestamp(deadline), duration_end).isoformat() if deadline else duration_end.isoformat()
                        if deadline:
                            campaign["deadline_at"] = deadline
                        request.setdefault("parameters", {})["distributed_campaign"] = campaign
                    if (shared_ledger and shared_campaign.get('objective_type') == 'generated'
                            and node_id in shared_campaign.get('generator_nodes', [])):
                        shared_job_id = f"graph:{parent.name}:{node_id}"
                        if not shared_ledger.reserve_job(shared_job_id, node_id):
                            current.update(status='pending', shared_campaign_wait='Shared native-generation concurrency is full.')
                            persist();continue
                        current['shared_job_id'] = shared_job_id
                    from mn_molecular_design_studio.quality_tools import uses_parallel_cpu

                    if uses_parallel_cpu(request["workflow"]):
                        cpu_cores = request.get("parameters", {}).get("cpu_cores") or settings["cpu_cores"]
                        request.setdefault("resources", {}).setdefault("cpu_cores", cpu_cores)
                    request.setdefault("resources", {}).setdefault("min_vram_gb", settings["min_vram_gb"])
                    child = _submit(request, parent, node, owner_id=owner_id, project_id=project_id,
                                    gpu_device=settings.get('gpu_device', gpu_device),
                                    **({"numbering": numbering} if numbering else {}))
                    metadata = read_json(child / "metadata.json")
                    current.update(status="queued", job_run_dir=str(child), job_code=metadata.get("job_code"), fingerprint=key, started_at=utc_now())
                    persist();progressed=True
                except Exception as exc:
                    if current.get('batches'):
                        candidate_execution.cancel(parent, {'nodes': {node_id: current}})
                        if shared_ledger:
                            for batch in current.get('batches', []):
                                attempt = (batch.get('attempts') or [{}])[-1]
                                shared_id = batch.pop('shared_job_id', None) or attempt.get('shared_job_id')
                                if shared_id:
                                    shared_ledger.finish_job(shared_id, 'failed')
                    shared_job_id = current.pop('shared_job_id', None)
                    if shared_ledger and shared_job_id:
                        shared_ledger.finish_job(shared_job_id, 'failed')
                    current.update(status="failed", error=str(exc));persist();progressed=True
            unresolved = [n for n in nodes if n not in outputs and node_states.get(n, {}).get("status") not in {"failed", "blocked"}]
            if not unresolved:
                break
            if not progressed:
                persist();time.sleep(2)
        from mn_molecular_design_studio.engine.workflow_engine.core.candidates import write_candidates
        candidates=[]
        surface_analyses=[]
        md_analyses=[]
        seen_analysis_runs=set()
        tile_runs=[]
        for node_id, output in outputs.items():
            if output.get("tile_run"):
                tile_runs.append({**output["tile_run"], "node_id": node_id})
            tile_runs.extend({**report, "node_id": node_id} for report in output.get("tile_runs", []))
            analyses = [*(output.get("analysis_runs") or []), *([output["analysis_run"]] if output.get("analysis_run") else [])]
            for analysis in analyses:
                identity = (str(analysis.get("task_group") or "detection"), str(analysis.get("run_id") or analysis.get("run_dir") or ""))
                if identity not in seen_analysis_runs:
                    seen_analysis_runs.add(identity)
                    destination = md_analyses if analysis.get("kind") == "md_analysis" else surface_analyses
                    destination.append(analysis)
            if nodes[node_id]["data"]["kind"] != "results":
                continue
            ancestors = ancestors_of(node_id)
            for candidate in _absolute_candidates(output) if output.get("candidates_jsonl") else []:
                if not output.get("candidate_set_manifest"):
                    candidate["candidate_id"] = f"{node_id}:{candidate['candidate_id']}"
                candidate.setdefault("raw_metadata", {})["pipeline_result_node"] = node_id
                if group := group_by_node.get(node_id):
                    candidate["raw_metadata"]["pipeline_target_group"] = {
                        key: group[key] for key in ("id", "name", "target_id", "structure_id")
                    }
                if graph.get("task_configuration"):
                    candidate["raw_metadata"]["pipeline_task"] = graph["task_configuration"].get("task_id")
                    # Record actual graph ancestry, including edited recipes,
                    # rather than infer provenance from menu labels/settings.
                    candidate["raw_metadata"]["pipeline_method_nodes"] = [
                        {"node_id": ancestor, "kind": nodes[ancestor]["data"]["kind"],
                         "parameters": nodes[ancestor]["data"]["params"]}
                        for ancestor in sorted(ancestors)
                        if NODE_CATALOG[nodes[ancestor]["data"]["kind"]]["category"] in
                        {"Design engine", "Design pipeline", "Structure prediction", "Sequence design"}]
                if graph.get('workflow_mode'):
                    from mn_molecular_design_studio.workflow_modes import describe, native_ranking
                    candidate['raw_metadata']['pipeline_workflow'] = describe(graph)
                    candidate['raw_metadata']['native_ranking'] = native_ranking(candidate)
                candidates.append(candidate)
            if output.get("candidate_set_manifest"):
                from mn_molecular_design_studio.candidate_sets import export_collection
                export_collection(parent, output, graph, node_states)
        write_candidates(parent, "visual_pipeline", candidates)
        from mn_molecular_design_studio.output_vocabulary import evidence_rows
        import pandas as pd
        pd.DataFrame(evidence_rows(candidates)).to_csv(parent / "artifacts/normalized_candidates/final_evidence.csv", index=False)
        if any(row.get("source_tool") in {candidate_execution.HYBRID_ASSESSMENT_TOOL, "pose_redocking", "ligand_pose_consensus"}
               for row in candidates):
            from mn_molecular_design_studio.docked_pose_shortlist import assessment_table

            pd.DataFrame(assessment_table(candidates)).to_csv(parent / "artifacts/paired_pose_assessment.csv", index=False)
        failures = [v for v in node_states.values() if v.get("status") in {"failed", "blocked"}]
        # Only new, explicitly configured comparisons permit partial success.
        # Legacy graphs retain their original failure semantics. Each comparison
        # branch owns a Results node, so a failed branch has no fan-in barrier.
        comparison = graph.get("task_configuration", {}).get("comparison") is True
        successful_results = [node_id for node_id in outputs if nodes[node_id]["data"]["kind"] == "results"
                              and node_states.get(node_id, {}).get("status") in {"completed", "cached"}
                              and (node_states[node_id].get('partial') or not any(node_states.get(a, {}).get("status") in {"failed", "blocked"}
                                          for a in ancestors_of(node_id)))]
        explicit_partial_results = [n for n in successful_results if node_states[n].get('partial')]
        success = not failures or bool(comparison or explicit_partial_results or run_groups) and bool(successful_results)
        comparison_status = "partial" if (failures or any(n.get('partial') for n in node_states.values())) and success else "failed" if failures else "completed"
        state["status"] = "completed" if success else "failed"
        state["comparison_status"] = comparison_status
        if shared_ledger and shared_campaign.get('objective_type') == 'generated':
            shared_ledger.finish_graph()
        persist()
        from mn_molecular_design_studio.workflow_modes import describe, observed_execution_plan
        workflow_summary = dict(**describe(graph), candidate_count=len(candidates),
            stage_counts={key: value.get('stage_counts', {}) for key, value in node_states.items()},
            execution_plan=observed_execution_plan(graph, node_states))
        campaign_stop_summaries = {node_id: value["campaign_stop"] for node_id, value in node_states.items()
                                   if isinstance(value.get("campaign_stop"), dict)}
        if campaign_stop_summaries:
            workflow_summary["campaign_stop"] = campaign_stop_summaries
        shared_summary = shared_ledger.summary() if shared_ledger else None
        if shared_summary:
            workflow_summary["shared_campaign"] = shared_summary
            state["shared_campaign"] = shared_summary
            persist()
        benchmark_tables = {node_id: value["benchmark_features"] for node_id, value in node_states.items()
                            if "benchmark_features" in value}
        if run_groups and benchmark_tables:
            tables = []
            for node_id, relative_path in benchmark_tables.items():
                frame = pd.read_csv(parent / relative_path, keep_default_na=False)
                group = group_by_node[node_id]
                frame.insert(0, "target_structure_id", group["structure_id"])
                frame.insert(0, "target_molecule_id", group["target_id"])
                frame.insert(0, "target_name", group["name"])
                tables.append(frame)
            report_path = "artifacts/grouped_benchmark_features.csv"
            pd.concat(tables, ignore_index=True).to_csv(parent / report_path, index=False)
            benchmark_tables["all_targets"] = report_path
        finish_job(parent, success, {"outputs": {"workflow_summary": workflow_summary, "candidates": candidates, "surface_analyses": surface_analyses, "md_analyses": md_analyses, "tile_runs": tile_runs, "pipeline_nodes": node_states,
                    "comparison_status": comparison_status, "successful_result_nodes": successful_results,
                    **({"target_groups": state["target_groups"]} if run_groups else {}),
                    **({"shared_campaign": shared_summary} if shared_summary else {})}, "metrics": {"candidate_count": len(candidates), "surface_analysis_count": len(surface_analyses), "md_analysis_count": len(md_analyses), "node_count": len(nodes), "cached_steps": sum(v.get("status")=="cached" for v in node_states.values()), "failed_steps": len(failures),
                    **({"shared_unique_accepted": shared_summary["unique_accepted"], "shared_accepted_target": shared_summary["accepted_target"]} if shared_summary and shared_summary.get('objective_type') == 'accepted' else {}),
                    **({"shared_generated_designs": shared_summary["generated_designs"], "shared_generated_target": shared_summary["generated_target"]} if shared_summary and shared_summary.get('objective_type') == 'generated' else {})}, "downstream_artifacts": {"candidates_jsonl": "artifacts/normalized_candidates/candidates.jsonl", "graph_snapshot": "graph_snapshot.json", "graph_execution": "graph_execution.json",
                    **({"benchmark_feature_tables": benchmark_tables} if benchmark_tables else {}),
                    **({"shared_campaign_ledger": "artifacts/shared_campaign/ledger.json"} if shared_summary else {})}})
        return parent
    except Exception:
        cancel_graph_children(parent)
        if shared_ledger and shared_campaign.get('objective_type') == 'generated':
            shared_ledger.finish_graph(interrupted=True)
        raise
    finally:
        signal.signal(signal.SIGTERM, old_handler)
