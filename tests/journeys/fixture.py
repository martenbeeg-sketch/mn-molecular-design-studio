"""Synthetic Studio records. Only the isolated journey runner may start this API."""
import json
import os
from pathlib import Path
from types import SimpleNamespace


def main():
    identity_socket = os.environ.pop("LAB_WORKSHOP_IDENTITY_SOCKET", None)
    home = Path.home()
    if (home != Path("/run/studio-journeys") or os.environ.get("STUDIO_JOURNEY_STAGE") != "isolated"
            or os.environ.get("MN_MOLECULAR_DESIGN_STUDIO_AUTH_MODE") != "production"):
        raise RuntimeError("Run through tests/journeys/run.sh")
    import uvicorn
    from mn_molecular_design_studio import api, auth, dataset_access, datasets, job_catalog, molecule_imports, workspace
    from mn_molecular_design_studio.cluster import config
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from test_dataset_selection_integrity import _versions
    from test_molecular_database_policy import _make_run, _pdb_efg_acd_complex

    if auth.is_development_mode() or not all(p.resolve().is_relative_to(home)
            for p in (workspace._studio_home(), auth._database_path(), config.home())):
        raise RuntimeError("Expected private sign-in, workspace and peer storage")
    workspace.ensure_studio_workspace()
    root = Path(workspace.load_settings()["results_directory"]).resolve()
    if not root.is_relative_to(home):
        raise RuntimeError("Expected private Results")
    password = os.environ["JOURNEY_PASSWORD"]
    admin = auth.create_initial_admin("instructor", "Instructor", password)
    project = workspace.create_project("Alpha", owner_id=admin["id"])
    workspace.create_project("Beta", owner_id=admin["id"])
    def account(name):
        person = auth.create_user(name.lower(), name, password + "1", actor=admin)
        auth.change_password(person["id"], password, forced=True)
        return person

    account("Ben")
    student = account("Anita")
    auth.grant_project_access(project["id"], student["id"], actor=admin)
    db = MolecularDatabase()
    _versions(db, user=student)

    def compounds(name, user, visibility):
        saved = db.import_records(user, molecule_imports.parse_smiles("CCO sample_A\nCC sample_B"),
                                  name=name, origin=datasets.input_origin(user))
        group = db.group(saved["group_id"], user)
        if visibility != "personal":
            projects = [project["id"]] if visibility == "project" else []
            dataset_access.save_sharing(db, user, group["id"], visibility, projects,
                                        expected_revision=datasets.source_revision(group))

    compounds("Chemistry", student, "personal")
    compounds("Course library", admin, "project")
    compounds("Lab samples", admin, "lab")
    candidates = [{"candidate_id": f"case-{i}", "source_tool": "boltz2", "binder_sequence": "ACD",
                   "binder_chains": ["B"], "target_chains": ["A"], "complex_pdb": f"model-{i}.pdb",
                   "metrics": {"rank": i, "native_pass_filters": False}} for i in (1, 2)]

    def example(task, name, **options):
        return _make_run(SimpleNamespace(root=root.parent / "database"), task, name, owner=student["id"],
                         project=project["id"], collection_policy="manual", **options)

    run = example("refolding", "class-exercise", candidates=candidates)
    for i in (1, 2):
        (run / f"model-{i}.pdb").write_text(_pdb_efg_acd_complex() + f"REMARK {i}\n")
    failed = example("ligand", "check-inputs", tool="rosetta_ligand", workflow="ligand.docking.rosetta_ligand",
                     status="failed", success=False)
    (failed / "stdout.log").write_text("Example input problem")
    pipeline = example("campaign", "pair-exercise", tool="visual_pipeline", workflow="visual_pipeline")
    graph = {"nodes": [{"id": "source", "data": {"label": "Molecular inputs"}},
                       {"id": "prediction", "data": {"label": "Predictions"}}],
             "edges": [{"source": "source", "target": "prediction"}]}
    tasks = [{"name": f"{seq}_{compound}", "compound_name": compound}
             for seq in ("First", "Second") for compound in ("sample_A", "sample_B")]
    execution = {"shared_campaign": {
        "status": "target_reached", "termination_reason": "target_reached", "objective_type": "generated",
        "objective_count": 20, "objective_target": 20, "attempts_authorized": 24, "max_attempts": 30,
        "scientifically_evaluated_designs": 18, "scientifically_passing_designs": 12,
        "scientifically_rejected_designs": 5, "scientifically_unresolved_designs": 1,
    }, "nodes": {
        "source": {"status": "completed", "output": {"molecule_task": {"compound_set_file": "saved.json"}}},
        "prediction": {"status": "completed", "candidate_count": 20,
                       "execution_specification": {"effective_parameters": {"tasks": tasks}}},
    }}
    (pipeline / "graph_snapshot.json").write_text(json.dumps(graph))
    (pipeline / "graph_execution.json").write_text(json.dumps(execution))
    for folder in (failed, run, pipeline):
        metadata = folder / "metadata.json"
        record = dict(json.loads(metadata.read_text()), run_id=folder.name, success=folder != failed,
                      created_at="2026-01-01T10:00:00+00:00", updated_at="2026-01-01T10:10:00+00:00")
        if folder == failed:
            record["worker_error"] = "Review the selected input file."
        metadata.write_text(json.dumps(record))
        job_catalog._upsert(root, folder, refresh_artifacts=True)

    completed = []

    def simulate_worker(path):
        # Exercise real API authentication, validation and source checks, then stop before dispatch.
        from mn_molecular_design_studio.engine.workflow_engine.core import jobs

        request = json.loads(path.read_text())
        if not request.get("source_job") or request["workflow"] not in {"analysis.sequence_clustering", "analysis.sequence_qc"}:
            raise ValueError("Unexpected submission in the journey test")
        job = jobs.create_job("analysis", "analysis", "example", {})
        jobs.finish_job(job.run_dir, success=True, result={"metrics": {"records": 1}})
        completed.append(job.run_dir.name)
        return {"job": {"job_code": f"SIMULATED-{len(completed)}", "task_group": "analysis", "run_dir": str(job.run_dir),
                        "run_id": job.run_dir.name, "status": "completed"}}

    api.submit_workflow_request = simulate_worker
    if path := identity_socket:
        from lab import identity
        from lab.migrate_identity import migrate
        from lab.identity_service import Server, StudioIdentity
        from lab.account_store import Store
        from workshop import Access
        from threading import Thread
        from mn_molecular_design_studio import workshop_identity as bridge

        assert Path(path) == home / "identity.sock"
        source = auth._database_path()
        access = Access(home / "access.sqlite")
        access.switch("studio", identity.ROUTES["studio"], True)
        for person in auth.list_users():
            access.save(person["id"], {"studio": "launch"}, 0)
        database = home / "identity.sqlite"
        migrate(source, access.path, destination=database)
        server = Server(Path(path), StudioIdentity(Store(database), access.path))
        Thread(target=server.serve_forever, daemon=True).start()
        os.environ[bridge.SOCKET] = path
        bridge.prepare(source)

    uvicorn.run(api.app, host="127.0.0.1", port=8766, log_level="warning")


if __name__ == "__main__":
    main()
