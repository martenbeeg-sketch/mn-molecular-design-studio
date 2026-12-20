import json
from pathlib import Path

import gemmi
import pytest

from mn_molecular_design_studio.bioemu_ensemble import system_records
from mn_molecular_design_studio.bioemu_ensemble_ui import linked_measurements
from mn_molecular_design_studio.molecular_database_ingest import ingest_run
from test_database_browser import database, USER, OTHER
from test_md_browser import _inventory
from test_ensemble_scope import _buttons, _launch
from test_molecular_database_policy import _make_run, _pdb_acd


def _example(db, systems=2, policy="automatic", tool="bioemu2_cuda", status="completed"):
    metrics = dict(mode="sample-equilibrium", systems=systems, samples_per_system=8, total_sampled_structures=systems*8)
    run = _make_run(db, "simulation", "ensemble-demo", owner=USER["id"], project="", status=status,
                    tool=tool, workflow="simulation." + tool, metrics=metrics, collection_policy=policy)
    root = run / "artifacts/bioemu2"
    records = []
    for i in range(systems):
        folder = root / f"system-{i+1:03}"
        folder.mkdir(parents=True, exist_ok=True)
        structure = gemmi.read_pdb_string(_pdb_acd())
        structure.setup_entities()
        structure.assign_label_seq_id()
        structure.make_mmcif_document().write_file(str(folder / "topology.cif"))
        (folder / "samples.xtc").write_bytes(b"fixture trajectory must stay outside the database")
        records.append({"output": str(folder.relative_to(run))})
    (root / "studio_summary.json").write_text(json.dumps(dict(records=records, mode=metrics["mode"],
                                                              num_samples_per_system=8)))
    return run, metrics


def test_portable_topology_keeps_systems_separate_and_private(database):
    run, _ = _example(database)
    assert ingest_run(run, database=database) == 2
    assert ingest_run(run, database=database) == 0
    assert not list(database.root.rglob("*.xtc"))
    for path in run.glob("artifacts/bioemu2/*/topology.cif"):
        path.unlink()
    _, outcomes = _inventory(database)
    assert [r["outcome_kind"] for r in outcomes] == ["BioEmu ensemble"] * 2
    assert {r["bioemu_ensemble"]["system"] for r in outcomes} == {1, 2}
    assert len({r["id"] for r in outcomes}) == 2
    with database.connection() as conn:
        assert all(Path(r[0]).is_relative_to(database.root) for r in conn.execute("SELECT path FROM molecule_structures"))
    for result in outcomes:
        assert database.structure_file(USER, result["structure_ids"][0]).is_file()
    assert not _inventory(database, OTHER)[1]


@pytest.mark.parametrize("policy,status", [("none", "completed"), ("manual", "completed"), ("automatic", "failed")])
def test_collection_policy_and_success_checks_still_apply(database, policy, status):
    run, _ = _example(database, policy=policy, status=status)
    assert not ingest_run(run, database=database)
    assert not _inventory(database)[1]


def test_reject_ambiguous_systems_and_external_paths_before_import(database):
    run, metrics = _example(database)
    summary = run / "artifacts/bioemu2/studio_summary.json"
    data = json.loads(summary.read_text())
    for output in ("../outside", "/tmp/other", data["records"][0]["output"]):
        data["records"][1]["output"] = output
        summary.write_text(json.dumps(data))
        with pytest.raises(ValueError):
            system_records(run, metrics)
    assert not _inventory(database)[1]


def test_linked_analysis_requires_the_specific_system_and_access(database, monkeypatch):
    run, _ = _example(database, tool="bioemu2")
    assert ingest_run(run, database=database) == 2
    index, (first, second) = _inventory(database)
    structure = first["structure_ids"][0]
    database.add_observation(first["group_id"], first["molecule_id"], "analysis", "analysis-a", {"example": 0},
                             context={"representation_id": structure, "task_group": "analysis", "run_id": "analysis-a"})
    assert len(linked_measurements(database, USER, index, first, structure)) == 1
    assert not linked_measurements(database, OTHER, index, first, structure)
    assert not linked_measurements(database, USER, index, second, second["structure_ids"][0])
    app = _launch(database, monkeypatch)
    assert len(_buttons(app, "open")) == 2
    _buttons(app, "open")[0].click().run()
    assert not app.exception
    assert any("Saved topology" in m.value for m in app.markdown)
    app.button(key="data-browser-back").click().run()
    assert len(_buttons(app, "open")) == 2


def test_unknown_component_types_only_change_the_preview(database, monkeypatch):
    from mn_molecular_design_studio.bioemu_ensemble_ui import _topology_view
    from mn_molecular_design_studio.engine.workflow_engine.app.components import molstar_viewer

    run, _ = _example(database, systems=1)
    path = next(run.glob("artifacts/bioemu2/*/topology.cif"))
    original = path.read_bytes()
    shown = []
    monkeypatch.setattr(molstar_viewer, "molstar_custom_component", lambda models, **kw: shown.extend(models))
    assert _topology_view("demo", path, 320)
    assert shown[0].representation_type == "cartoon"
    assert path.read_bytes() == original
    preview = gemmi.cif.read_string(shown[0].pdb).sole_block()
    assert preview.get_mmcif_category("_atom_site.") == gemmi.cif.read_file(str(path)).sole_block().get_mmcif_category("_atom_site.")
