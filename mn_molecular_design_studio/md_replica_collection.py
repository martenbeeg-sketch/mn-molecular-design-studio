"""Assemble a Study from completed OpenMM replicas and their analyzed evidence."""
from __future__ import annotations

from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path, PurePosixPath
from statistics import mean, stdev

from mn_molecular_design_studio.md_amber_system import AMBER_TOPOLOGIES, amber_topology_digest
from mn_molecular_design_studio.md_atom_interactions import INTERACTIONS, interaction_residues

_ARTIFACT_LIMIT = 32 * 1024 * 1024
_PRODUCTION_SETTINGS = (
    "production_length_ns", "production_timestep_fs", "production_report_interval",
    "replica_equilibration_steps", "preparation_protocol", "temperature", "pressure",
    "padding_nm", "ionic_strength", "box_shape", "forcefield_method", "protein_forcefield_method",
    "water_model", "charge_method", "hydrogen_mass_amu", "mmgbsa_backend",
    "mmgbsa_start_pct", "mmgbsa_end_pct", "mmgbsa_stride",
)
_SERIES_COLUMNS = {
    "time_ns": "time_ns",
    "backbone_rmsd_angstrom": "protein_aligned_backbone_rmsd_angstrom",
    "ligand_rmsd_angstrom": "ligand_rmsd_angstrom",
    "minimum_protein_distance_angstrom": "protein_ligand_minimum_distance_angstrom",
    "protein_rg_angstrom": "protein_rg_angstrom",
    "ligand_rg_angstrom": "ligand_rg_angstrom",
    "complex_rg_angstrom": "complex_rg_angstrom",
}


def _read(root, relative):
    """Read bounded files in a staged, authorized Results snapshot."""
    path = (root / relative).resolve(strict=True)
    if Path(relative).is_absolute() or not path.is_relative_to(root) or not path.is_file():
        raise ValueError("A replica artifact points outside its Results snapshot.")
    with path.open("rb") as handle:
        data = handle.read(_ARTIFACT_LIMIT + 1)
    if len(data) > _ARTIFACT_LIMIT:
        raise ValueError(f"Replica summary artifact exceeds the size limit: {relative}")
    return data


def _json(root, path):
    value = json.loads(_read(root, path))
    if not isinstance(value, dict):
        raise ValueError(f"Expected a JSON object in {path}.")
    return value


def _number(value):
    if isinstance(value, bool):
        raise ValueError("Expected a numeric replica result.")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("Replica result contains a non-finite number.")
    return result


def _completed(root, project_id, owner_id):
    meta = _json(root, "metadata.json")
    if (meta.get("status") not in {"completed", "succeeded"}
            or meta.get("studio_owner_id") != owner_id or meta.get("studio_project_id") != project_id
            or not meta.get("run_id")):
        raise ValueError("Every source report must be a completed run in the authorized project.")
    return str(meta["run_id"])


def collect_md_replicas(snapshots, study_identity, destination, *, owner_id, project_id):
    """Validate already-staged reports and assemble compact Results artifacts.

    Each snapshot carries an explicit replica number, source workstation, pipeline
    reference and validated local snapshots of its production and analysis runs.
    SQL publication is performed separately through the MD observation importer.
    """
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import write_json
    from mn_molecular_design_studio.md_database import _endpoint_observations

    if len(snapshots) < 2 or len(snapshots) > 16:
        raise ValueError("Select between two and sixteen completed MD replicas.")
    replica_numbers = [row["replica"] for row in snapshots]
    if any(type(number) is not int or number < 1 for number in replica_numbers) or len(set(replica_numbers)) != len(snapshots):
        raise ValueError("Replica numbers must be unique positive integers.")
    if not study_identity.get("study_id"):
        raise ValueError("Supply the shared study identity for these replicas.")
    destination = Path(destination)
    artifacts, production_runs, endpoints, replicas, series, contact_sets = {}, [], [], [], [], []
    signature = None
    shared_topologies = None
    preparations = {}
    seeds, production_ids = set(), set()
    ligand_depiction = None
    for row in sorted(snapshots, key=lambda item: item["replica"]):
        number = row["replica"]
        production, analysis = (Path(row[key]).resolve(strict=True) for key in ("production", "analysis"))
        run_id = _completed(production, project_id, owner_id)
        analysis_id = _completed(analysis, project_id, owner_id)
        native = _json(production, "artifacts/md/result.json")
        config = _json(production, "artifacts/input/openmm_config.json")
        summary = _json(analysis, "artifacts/md_analysis/summary.json")
        source = summary["source"]["trajectory"]
        md = native["md_result"]
        trajectory = PurePosixPath(md["output_files"]["production_trajectory"])
        if (summary.get("success") is not True or native.get("success") is not True
                or not str(source.get("path") or "").endswith(f"/{run_id}/{trajectory.relative_to('/work').as_posix()}")
                or len(source.get("sha256") or "") != 64):
            raise ValueError(f"Replica {number} analysis does not verify the matching production trajectory.")
        stats = md["equilibration_stats"]["production"]
        if (stats.get("production_unrestrained") is not True
                or _number(stats["duration_ns"]) != _number(config["production_length_ns"])):
            raise ValueError(f"Replica {number} did not complete the requested unrestrained production duration.")
        gb_results, error = _endpoint_observations({"success": True, "mmgbsa": native["mmgbsa"]})
        energies = dict(gb_results).get("md.mmgbsa.gb") or {}
        if error or "delta_g_bind_kcal_mol" not in energies:
            raise ValueError(f"Replica {number} lacks valid MM/GBSA results.")
        seed = config["replica_seed"]
        if seed in seeds or run_id in production_ids:
            raise ValueError("Every replica must come from a different run and seed.")
        seeds.add(seed)
        production_ids.add(run_id)
        input_digests = {
            name: hashlib.sha256(_read(production, f"artifacts/input/{name}")).hexdigest()
            for name in ("complex.pdb", "ligand.sdf")
        }
        settings = {key: config.get(key) for key in _PRODUCTION_SETTINGS}
        preparation = config.get("prepared_amber_system") or {}
        if preparation_id := preparation.get("source_run_id"):
            preparations[preparation_id] = {
                "run_id": preparation_id, "protocol": config.get("preparation_protocol"),
                "coordinates_sha256": preparation.get("coordinates_sha256"),
                "solvation": preparation.get("solvation"),
            }
        if settings["mmgbsa_backend"] == "ambertools_mmpbsa":
            try:
                topologies = {
                    name: amber_topology_digest(_read(production, f"artifacts/md/ambertools_topology/{name}"))
                    for name in AMBER_TOPOLOGIES
                }
            except (OSError, ValueError) as exc:
                raise ValueError(f"Replica {number} lacks verifiable Amber topology files.") from exc
            if shared_topologies is not None and topologies != shared_topologies:
                raise ValueError(f"Replica {number} used different Amber topology parameters.")
            shared_topologies = topologies
        comparison_parameters = dict(summary["parameters"])
        numbering = summary.get("residue_numbering") or {}
        residue_aliases = {}
        if numbering.get("scheme") != "source_author" and (production / "source_residue_mapping.json").is_file():
            from mn_molecular_design_studio.md_residue_numbering import (
                author_label, numbering_metadata, protein_residue_name, validate_residue_mapping,
            )

            mapping = validate_residue_mapping(_json(production, "source_residue_mapping.json"))
            residue_table = summary["artifacts"]["residue_contacts_csv"]
            contact_rows = sorted(csv.DictReader(_read(analysis, residue_table).decode().splitlines()),
                                  key=lambda row: int(row["residue_index"]))
            if len(contact_rows) != len(mapping["residues"]) or len({row["residue"] for row in contact_rows}) != len(contact_rows):
                raise ValueError("The analysis does not cover the verified source residue map.")
            for contact, original in zip(contact_rows, mapping["residues"], strict=True):
                label = contact["residue"]
                if protein_residue_name(label.rsplit(":", 1)[-1]) != protein_residue_name(original["structure_residue_name"]):
                    raise ValueError("The analysis residue order disagrees with the verified source map.")
                residue_aliases[label] = author_label(original)
            numbering = numbering_metadata("source_author", mapping, mapping_applied_to="replica comparison")
        comparison = (input_digests, settings, comparison_parameters, numbering.get("scheme"))
        if signature is not None and signature != comparison:
            raise ValueError("Replica inputs, simulation settings or analysis settings differ.")
        signature = comparison
        paths = summary["artifacts"]
        inventory = {
            name: _read(analysis, paths[name]) for name in
            ("timeseries_csv", "residue_contacts_csv", "ligand_interactions_json", "ligand_atom_pairs_csv", "rmsf_csv")
        }
        for name in ("selected_ligand_pdb", "residue_mapping_json"):
            if relative := paths.get(name):
                inventory[name] = _read(analysis, relative)
        if ligand_depiction is None and inventory.get("selected_ligand_pdb") and study_identity.get("ligand_smiles"):
            from rdkit.Chem import rdDepictor
            from mn_molecular_design_studio.md_atom_interactions import _named_ligand

            molecule, names = _named_ligand(study_identity["ligand_smiles"], inventory["selected_ligand_pdb"].decode())
            rdDepictor.Compute2DCoords(molecule)
            coords = molecule.GetConformer().GetPositions().tolist()
            ligand_depiction = {
                "atoms": [{"name": name, "symbol": atom.GetSymbol(), "x": xy[0], "y": xy[1]}
                          for name, atom, xy in zip(names, molecule.GetAtoms(), coords, strict=True)],
                "bonds": [{"begin": bond.GetBeginAtomIdx(), "end": bond.GetEndAtomIdx(),
                           "order": bond.GetBondTypeAsDouble()} for bond in molecule.GetBonds()],
            }
        interactions = json.loads(inventory["ligand_interactions_json"])
        contacts = {residue_aliases.get(item["residue"], item["residue"]): item
                    for item in interaction_residues(interactions)}
        if not contacts or (contact_sets and contacts.keys() != contact_sets[0].keys()):
            raise ValueError("Replica reports must identify the same protein residues.")
        contact_sets.append(contacts)
        time_rows = list(csv.DictReader(inventory["timeseries_csv"].decode().splitlines()))
        if len(time_rows) != summary["metrics"]["selected_frame_count"]:
            raise ValueError(f"Replica {number} time series disagrees with the reported analyzed frame count.")
        series.append({"replica": number, **{
            key: [_number(time_row[column]) for time_row in time_rows]
            for key, column in _SERIES_COLUMNS.items()
        }})
        prefix = f"artifacts/md/replicas/{number}"
        for name, data in inventory.items():
            relative = prefix + "/" + PurePosixPath(paths[name]).name
            artifacts[relative] = data
            paths[name] = relative
        summary["artifacts"] = {key: paths[key] for key in inventory}
        summary.pop("interaction_frames", None)
        summary.pop("additional_interaction_methods", None)
        artifacts[prefix + "/summary.json"] = summary
        endpoint_path = prefix + "/mmgbsa.json"
        endpoint = {
            key: value for key, value in native["mmgbsa"].items()
            if key in {"status", "method", "units", "units_secondary", "execution", "delta", "gb", "pb"}
        }
        view = native["mmgbsa"].get("interaction_view")
        if isinstance(view, dict) and isinstance(view.get("path"), str) and view["path"]:
            try:
                html = _read(production, view["path"])
            except (OSError, ValueError):
                pass
            else:
                view_path = prefix + "/structure_3d.html"
                artifacts[view_path] = html
                endpoint["interaction_view"] = {**view, "path": view_path}
        artifacts[endpoint_path] = {"success": True, "mmgbsa": endpoint}
        source_ref = {"node_id": row["node_id"], "pipeline_reference": row["pipeline_reference"],
                      "task_group": "ligand-md", "run_id": run_id, "analysis_run_id": analysis_id}
        production_runs.append({"run_id": run_id, "repeat_index": number, "status": "completed",
            "target_duration_ns": config["production_length_ns"], "segment_duration_ns": stats["duration_ns"],
            "replica_seed": seed, "source": source_ref, "trajectory_sha256": source["sha256"]})
        endpoints.append({"run_id": run_id, "result_path": endpoint_path, "status": "completed",
            "backend": config["mmgbsa_backend"], "source_production_run_id": run_id,
            "source_md_job": source_ref, "parameters": {key: value for key, value in settings.items() if key.startswith("mmgbsa_")}})
        replicas.append({"replica": number, "run_id": run_id, "status": "success", **summary["metrics"],
            "endpoint_status": "success", "delta_g_bind_kcal_mol": energies["delta_g_bind_kcal_mol"], "source": source_ref})

    labels = list(contact_sets[0])
    fields = {kind: field for kind, (_, field, _) in INTERACTIONS.items()}
    matrix = {field: [[contacts[label]["occupancies"].get(kind) for contacts in contact_sets] for label in labels]
              for kind, field in fields.items()}
    consensus = [{"residue": label, **{"mean_" + field: mean(values) for field, rows in matrix.items()
                 if (values := [value for value in rows[index] if value is not None])}}
                 for index, label in enumerate(labels)]
    for row in consensus:
        ligand_atoms = Counter(contacts[row["residue"]]["ligand_atom"] for contacts in contact_sets
                               if contacts[row["residue"]]["ligand_atom"])
        if ligand_atoms:
            row["top_ligand_atom"] = ligand_atoms.most_common(1)[0][0]
    energies = [item["delta_g_bind_kcal_mol"] for item in replicas]
    endpoint_stats = {"mean_kcal_mol": mean(energies), "sample_sd_kcal_mol": stdev(energies), "replica_count": len(energies)}
    report_path = "artifacts/md/replica_comparison.json"
    artifacts[report_path] = {"success": True, "replicas": replicas, "replica_series": series,
        "contact_consensus": consensus, "contact_matrix": {"residues": labels,
            "replicas": [row["replica"] for row in replicas], **matrix},
        "aggregate": {"mmgbsa": endpoint_stats}, "parameters": comparison_parameters,
        "residue_numbering": numbering, "ligand_depiction": ligand_depiction}
    target_provenance = dict(study_identity.get("target_provenance") or {})
    if preparations:
        existing = {row["run_id"]: row for row in target_provenance.get("preparations", [])}
        target_provenance["preparations"] = list((preparations | existing).values())
    manifest = {"schema_version": 1, "studies": [{**study_identity, "md_engine": "OpenMM",
        "target_provenance": target_provenance,
        "provenance": {**(study_identity.get("provenance") or {}), "input_sha256": input_digests,
                       "simulation_settings": settings,
                       **({"amber_topology_sha256": shared_topologies} if shared_topologies else {})},
        "production_runs": production_runs, "mmgbsa_runs": endpoints,
        "analysis_runs": [{"run_id": destination.name, "status": "completed", "result_path": report_path}]}]}
    for relative, data in artifacts.items():
        path = destination / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(data, bytes):
            path.write_bytes(data)
        else:
            write_json(path, data)
    write_json(destination / "artifacts/md/study.json", manifest)
    return endpoint_stats


def publish_md_replica_study(snapshots, study_identity, user, project_id, *, name):
    """Publish curator-verified analysis and MM/GBSA observations to an existing molecule."""
    from mn_molecular_design_studio.auth import require_project_access
    from mn_molecular_design_studio.collection_policy import collection_scope
    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import create_job, finish_job, submission_tags
    from mn_molecular_design_studio.md_database import _identity, ingest_completed_md_run
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from mn_molecular_design_studio.workspace import mark_studio_job, validate_project_id

    project_id = validate_project_id(project_id)
    require_project_access(user, project_id)
    database = MolecularDatabase()
    _, error = _identity(study_identity, database, user)
    if error:
        raise ValueError(f"Cannot verify the source molecule for this study: {error}")
    owner_id = str(user["id"])
    dependencies = [{"cluster_job_id": row["pipeline_reference"].removeprefix("cluster:")} for row in snapshots]
    with collection_scope("manual"), submission_tags(
        studio_owner_id=owner_id, studio_project_id=project_id, dependency_refs=dependencies,
    ):
        job = create_job("md-analysis", "md_analysis", "md_analysis", {}, {"job_name": name})
        try:
            endpoint = collect_md_replicas(snapshots, study_identity, job.run_dir, owner_id=owner_id, project_id=project_id)
        except Exception as exc:
            finish_job(job.run_dir, False, {"error": str(exc)})
            raise
        mark_studio_job({"run_dir": str(job.run_dir)}, project_id=project_id, owner_id=owner_id)
        finish_job(job.run_dir, True, {
            "outputs": {"md_study": "artifacts/md/study.json", "replica_comparison": "artifacts/md/replica_comparison.json"},
            "metrics": endpoint,
        })
    observations = ingest_completed_md_run(job.run_dir, database=database)
    if observations < 2 * len(snapshots):
        raise ValueError(f"Results {job.run_id} were created, but SQL imported {observations} observations. See its MD ingestion report.")
    return job.run_dir, observations
