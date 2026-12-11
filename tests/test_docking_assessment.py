"""The combined job keeps coordinate files local and pairs outcomes by compound ID."""

from mn_molecular_design_studio.engine.workflow_engine.core import candidates, jobs
from mn_molecular_design_studio.engine.workflow_engine.workflows import docking_assessment, ligand_tools, quality, quality_ligands
from mn_molecular_design_studio.ligand_compounds import write_compound_set


def test_hybrid_worker_keeps_artifacts_local_and_pairs_incomplete_rows(tmp_path, monkeypatch):
    manifest = tmp_path / "compounds.json"
    write_compound_set(manifest, name="Test", owner_id="user", project_id="project", created_at="",
        compounds=[{"compound_id": "a", "smiles": "CCO", "properties": {"tralpha_vina_score": -10.}},
                   {"compound_id": "b", "smiles": "CCN"}])
    run = tmp_path / "job"
    target = tmp_path / "original.pdb"
    ligand = tmp_path / "original.sdf"
    monkeypatch.setattr(docking_assessment, "validate_request", lambda *args, **kwargs: None)
    monkeypatch.setattr(docking_assessment, "identity", lambda: "workstation")
    monkeypatch.setattr(docking_assessment, "_native_reference",
        lambda *args: (run / "query.json", {"interface_reu": -25., "contacts": []}))

    def dock(**parameters):
        assert parameters["mode"] == "hybrid" and parameters["num_modes"] == 1
        assert parameters["align_longest_axis_to_x"]
        assert parameters["alignment_ligand_sdf"] == parameters["reference_ligand_sdf"]
        ligand_tools.validate_ligand_tool_request("ligand.docking.unidock_pro", parameters, require_files=False)
        child = jobs.create_job("ligand-docking", "ligand_docking", "unidock_pro", {}, {"gpu_device": "0"})
        jobs.update_status(child.run_dir, "running")
        assert jobs.read_json(child.run_dir / "metadata.json")["resource_allocation"]["gpu_device"] == "0"
        (child.run_dir / "artifacts/poses").mkdir(parents=True)
        pose = child.run_dir / "artifacts/poses/a.pdbqt"
        pose.touch()
        jobs.write_json(child.run_dir / "result.json", {"success": True})
        (child.run_dir / "artifacts/docking_scores.csv").write_text("compound_id,error\na,\nb,Preparation failed\n")
        return child.run_dir

    def assess(source, submitted, **parameters):
        child = jobs.create_job("analysis", "analysis", "docked_pose_assess", {})
        assert parameters["cpu_cores"] == 16
        pose, = candidates.read_candidates(submitted)
        assert pose["raw_metadata"]["shortlist_pose_id"] == "pose-a"
        candidates.write_candidates(child.run_dir, "docked_pose_assess", [{
            "candidate_id": "pose-a", "raw_metadata": {
                **pose["raw_metadata"], "worker_structure": "cluster://workstation/analysis/test/artifacts/refined.pdb",
            }, "metrics": {"rosetta_ligand_interface_reu": -20.,
                           "shortlist_preferred_contacts_evaluated": 1, "shortlist_preferred_contacts_matched": 0},
        }])
        jobs.write_json(child.run_dir / "result.json", {"scientific_status": "valid"})
        return child.run_dir

    def docked_candidates(child):
        return [{"candidate_id": "pose-a", "complex_pdb": str(child / "artifacts/poses/a.pdbqt"),
                 "metrics": {"best_score_kcal_mol": -9.}, "raw_metadata": {"compound_id": "a",
                 "source_structure_digest": "digest"}}]

    monkeypatch.setattr(ligand_tools, "run_ligand_unidock_pro", dock)
    monkeypatch.setattr(quality_ligands, "docking_candidates", docked_candidates)
    monkeypatch.setattr(quality, "run_docked_pose_assess", assess)
    jobs.write_json(run / "metadata.json", {"scheduler_backend": "mn-compute-scheduler",
                                            "resource_allocation": {"gpu_device": "0"}})
    def unexpected_lock(*args):
        raise AssertionError("Docking tried to reserve the batch GPU again.")

    monkeypatch.setattr(jobs, "_acquire_resource_lock", unexpected_lock)
    with jobs.adopt_next_job_creation(jobs.JobPaths("ligand-docking", "test", run)):
        docking_assessment.run_unidock_pro_assessment(target, manifest, ligand, 0., 0., 0.,
                                                       contact_residue="X:331:ASN")
    paired, unresolved = candidates.read_candidates(candidates.candidates_jsonl_path(run))
    assert paired["candidate_id"] == "a"
    assert paired["metrics"]["vina_score_delta_beta_minus_alpha"] == 1
    assert paired["metrics"]["rosetta_interface_delta_vs_native_reu"] == 5
    assert paired["metrics"]["target_side_chain_hydrogen_bond"] is False
    assert paired["raw_metadata"]["worker_structure"] == (
        "cluster://workstation/ligand-docking/test/artifacts/assessment/artifacts/refined.pdb"
    )
    assert all(not row.get("complex_pdb") for row in (paired, unresolved))
    assert unresolved["candidate_id"] == "b" and unresolved["metrics"]["docking_error"] == "Preparation failed"
    assert jobs.read_json(run / "result.json")["scientific_status"] == "partial"


def test_hybrid_placement_keeps_exact_pins_for_each_workstation():
    from mn_molecular_design_studio.cluster.capabilities import requirements
    from mn_molecular_design_studio.cluster.store import Store

    first = "00000000-0000-0000-0000-000000000001"
    second = "00000000-0000-0000-0000-000000000002"
    tag = "mn-docking-suite:cu128-sm120fix"
    fingerprints = {first: "sha256:" + "a" * 64, second: "sha256:" + "b" * 64}
    needs = requirements({"workflow": "ligand.docking.unidock_pro_assessment",
        "parameters": {"docking_image_pins": fingerprints}}, installed_images={tag: fingerprints[first]})
    snapshot = {"accept_jobs": True, "scheduler_online": True, "code_revision": needs["code_revision"],
                "images": {name: "present" for name in needs["images"]}}
    workstation = {"id": second, "availability": "online", "snapshot": snapshot}
    snapshot["images"][tag] = fingerprints[first]
    assert not Store.compatible(workstation, needs)
    snapshot["images"][tag] = fingerprints[second]
    assert Store.compatible(workstation, needs)
