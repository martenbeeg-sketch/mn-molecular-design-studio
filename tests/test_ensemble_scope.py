"""Study navigation uses saved observations and keeps raw trajectories out of the browser."""
from copy import deepcopy

import pytest

from mn_molecular_design_studio.ensemble_scope import filtered, reconcile, studies
from mn_molecular_design_studio.md_browser import MDArtifactReader
from test_data_browser_home import _app
import test_database_browser
from test_md_browser import _add_md, _cached, _inventory, _reader

database = test_database_browser.database


def _buttons(app, prefix):
    assert not app.exception
    return [button for button in app.button if (button.key or "").startswith("ensemble-" + prefix + "-")]


def _checks(app):
    assert not app.exception
    return [item for item in app.checkbox if (item.key or "").startswith("ensemble-check-")]


def _launch(database, monkeypatch):
    app = _app(database, monkeypatch)
    app.button(key="home-card-ensemble").click().run()
    assert not app.exception
    assert any(h.value == "EnsembleScope" for h in app.subheader)
    return app


def test_study_filters_keep_pose_identity_and_analysis_only_records(database):
    _add_md(database)
    _add_md(database, replica=2, run="two")
    _add_md(database, study="second", run="measurements", namespace="md.mmgbsa.gb", pdb="3GWS")
    _, results = _inventory(database)
    available = studies(results)
    assert len(available) == 2
    production, = filtered(available.values(), "4lnw STUDY-ONE-pose", engine="OpenMM")
    assert production.replicas == 2 and production.segments == 2 and not production.reports
    endpoint, = filtered(available.values(), target="TRβ · 3GWS", coverage="MM/GBSA")
    assert endpoint.coverage == "Analysis only" and endpoint.replicas is None
    assert not filtered(available.values(), "3GWS", coverage="With production")
    assert not filtered(available.values(), "3GWS", engine="GROMACS")
    copies = [deepcopy(r) for r in results if r["outcome_kind"] == "Dynamics"]
    for row in copies:
        row["md_label"] = "Same label"
    assert len({s.name for s in studies(copies).values()}) == 2
    state = {"focus": endpoint.id, "checked": list(available), "compare": True}
    assert reconcile(state, {production.id})
    assert state == {"checked": [production.id]}


def test_paging_compare_and_back_preserve_exact_studies_without_fetching_files(database, monkeypatch):
    requests = []
    monkeypatch.setattr(MDArtifactReader, "text", lambda self, path, *a, **kw: requests.append(path))
    for i in range(9):
        _add_md(database, study=f"s{i}", run=f"run{i}", pdb="1ABC" if i else "4LNW")
    app = _launch(database, monkeypatch)
    assert len(_checks(app)) == 8
    first = _checks(app)[0].key
    app.checkbox(key=first).check().run()
    assert app.button(key="ensemble-compare").disabled
    app.button(key="ensemble-next").click().run()
    last, = _checks(app)
    last.check().run()
    app.button(key="ensemble-compare").click().run()
    assert len(_buttons(app, "detail")) == 2
    _buttons(app, "detail")[0].click().run()
    assert not app.exception
    assert app.session_state["data-browser-ensemble"]["focus"] == first.removeprefix("ensemble-check-")
    assert "Summary" in app.pills[-1].options
    app.button(key="data-browser-back").click().run()
    assert len(_buttons(app, "detail")) == 2
    app.button(key="data-browser-back").click().run()
    assert len(_checks(app)) == 1 and _checks(app)[0].value
    app.text_input(key="ensemble-search").set_value("missing").run()
    assert not _checks(app)
    app.text_input(key="ensemble-search").set_value("").run()
    assert app.checkbox(key=first).value
    app.button(key="ensemble-clear").click().run()
    assert all(not c.value for c in _checks(app))
    app.button(key="ensemble-layout").click().run()
    assert not app.exception and not _buttons(app, "open")
    assert app.session_state["data-browser-layout"] == "Table"
    app.button(key="ensemble-layout").click().run()
    assert len(_buttons(app, "open")) == 8
    assert not requests


def test_analysis_only_study_keeps_measurements_and_cannot_offer_unlinked_plots(database, monkeypatch):
    _add_md(database, study="reports", namespace="md.analysis", run="report")
    _add_md(database, study="simulation", run="simulation")
    app = _launch(database, monkeypatch)
    app.selectbox(key="ensemble-coverage").select("Analysis only").run()
    single, = _buttons(app, "open")
    single.click().run()
    assert not app.exception and any("no production" in i.value for i in app.info)
    assert app.pills[-1].options == ["Summary", "Measurements", "Provenance"]
    assert all(s.label != "Production segment" for s in app.selectbox)
    app.button(key="data-browser-back").click().run()
    assert len(_buttons(app, "open")) == 1
    app.button(key="data-browser-back").click().run()
    assert app.button(key="home-card-ensemble")


def test_reset_filters_retains_checked_studies_and_shortcut_opens_exact_energy(database, monkeypatch):
    _add_md(database, study="energy-only", namespace="md.mmgbsa.gb", run="measurements")
    _add_md(database, study="production", run="other")
    app = _launch(database, monkeypatch)
    app.selectbox(key="ensemble-coverage").select("Analysis only").run()
    checked, = _checks(app)
    checked.check().run()
    app.button(key="ensemble-reset").click().run()
    assert len(_checks(app)) == 2 and app.checkbox(key=checked.key).value
    _buttons(app, "shortcut-energy")[0].click().run()
    assert not app.exception
    assert app.pills[-1].value == "Endpoint energy"
    assert app.session_state["data-browser-ensemble"]["focus"] == checked.key.removeprefix("ensemble-check-")


def test_study_details_keep_replica_controls_with_their_reports(database, monkeypatch):
    reader, _, _ = _reader(database)
    _cached(reader, reader.observation["context"]["source_summary_relative_path"], {"success": True, "md_result": {
        "status": "completed", "analytics": {"rmsd": {"time_ps": [0, 1000], "backbone_rmsd_angstrom": [0, 1]}}}})
    _add_md(database, replica=2, run="other")
    app = _launch(database, monkeypatch)
    _buttons(app, "open")[0].click().run()
    assert not app.exception
    assert not any(s.label == "Replica" for s in app.selectbox)
    app.pills[-1].set_value("Dynamics").run()
    assert not app.exception
    assert next(s for s in app.selectbox if s.label == "Replica").options == ["1", "2"]
    assert app.get("arrow_vega_lite_chart") or app.get("vega_lite_chart")
    app.pills[-1].set_value("SQL summary").run()
    assert not app.exception
    assert not any(s.label == "Replica" for s in app.selectbox)
    assert len(app.dataframe) == 1
    assert set(app.dataframe[0].value["Replica"]) == {"1", "2"}


@pytest.mark.parametrize("ext", ["xtc", "trr", "dcd", "nc", "XTC"])
def test_trajectory_is_rejected_before_fetch(database, ext):
    reader, _, _ = _reader(database)
    reader.fetch_text = lambda *a: pytest.fail("trajectory transfer attempted")
    with pytest.raises(ValueError):
        reader.text("artifacts/md/production." + ext)
