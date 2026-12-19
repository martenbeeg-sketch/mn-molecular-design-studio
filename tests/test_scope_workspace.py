"""One exact compound selection for the list, inspectors and downstream analyses."""
import streamlit as st
from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import scope_compound_list_ui as cards
from mn_molecular_design_studio import small_molecule_scope as scope
from mn_molecular_design_studio import scope_workspace as workspace
from test_scope_interactions import description


KEY = "screen-scope-" + scope.digest("collection")


def test_paging_and_filtering_keep_the_exact_structure():
    items = [("same", "C" * n) for n in range(1, 10)]
    assert cards.window(items, items[7]) == (items[6:], items[7], 6)
    assert cards.window(items[::-1], items[7]) == (items[::-1][:6], items[7], 0)
    assert cards.window(items[:1], items[7]) == ([items[0]], items[0], 0)
    assert cards.window([], items[7]) == ([], None, 0)


def _app(monkeypatch, *, reports=None, observations=None):
    monkeypatch.setattr(workspace.maps, "evidence", lambda *_: (reports or {}, {}, observations or {}))
    monkeypatch.setattr(workspace.maps, "show_report", lambda *a, **kw: st.caption("Saved map"))
    app = AppTest.from_string("""
import streamlit as st
from pathlib import Path
from types import SimpleNamespace
from mn_molecular_design_studio import scope_workspace as workspace
from test_small_molecule_scope import USER, row

compound = ("A", "CO")
rows = [row(identity=compound, candidate="pose-a", status="measured", PoseBusters="Pass"),
        row(identity=("A", "CC"), candidate="pose-b", status="measured"),
        row(identity=compound, candidate="pose-c", status="measured", run="two")]
workspace.render(SimpleNamespace(path=Path("test")), USER, workspace.scope.by_compound(rows),
                 "collection", {}, None, None, None,
                 original=lambda row, key: st.text("original " + row["candidate"]),
                 inspect=lambda row: st.text("analyze " + row["candidate"]),
                 history=lambda identity: st.text("history " + identity[1]))
""", default_timeout=15)
    app.session_state[KEY+"-active"] = ("A", "CC")
    return app.run()


def _tab(app, name):
    app.session_state[KEY+"-analysis-view"] = name
    app.run()
    assert not app.exception


def test_unmapped_pose_remains_browsable_and_has_no_substitute(monkeypatch):
    reports = {("one", "pose-a"): description(("A:7:SER", "hydrogen_bond", "SC"))}
    app = _app(monkeypatch, reports=reports)
    assert not app.exception
    assert "original pose-b" in [t.value for t in app.text]
    app.session_state[KEY+"-mode"] = "Compare 3D"
    _tab(app, "History")
    assert "history CC" in [t.value for t in app.text]
    assert any("No pose of this compound" in t.value for t in app.info)
    _tab(app, "Analyze")
    assert "analyze pose-b" in [t.value for t in app.text]
    _tab(app, "Interactions")
    kind = next(s for s in app.selectbox if s.label == "Interaction type")
    kind.select("hydrogen_bond").run()
    assert any(t.value == "Saved map" for t in app.caption)
    residue = next(s for s in app.selectbox if s.label == "Residue · frequency")
    residue.select(("author", "ref", "A:277:SER")).run()
    app.button(key=KEY+"-reset").click().run()
    _tab(app, "Quality")
    assert next(s for s in app.selectbox if s.label == "Residue · frequency").value is None
    assert "original pose-b" in [t.value for t in app.text]


def test_comparison_requires_a_mapping_across_references(monkeypatch):
    hit = ("A:7:SER", "hydrogen_bond", "SC")
    app = _app(monkeypatch, reports={
        ("one", "pose-a"): description(hit),
        ("two", "pose-c"): description(hit, reference="different"),
    })
    app.session_state[KEY+"-mode"] = "Compare 2D"
    residue = next(s for s in app.selectbox if s.label == "Residue · frequency")
    residue.select(("author", "ref", "A:277:SER")).run()
    assert not app.exception
    assert any("No equivalent residue" in t.value for t in app.caption)
    mapping = next(s for s in app.selectbox if s.label.startswith("Compare with ·"))
    assert mapping.value is None
    app.session_state[KEY+"-mode"] = "Compare 2D"
    mapping.select(("author", "different", "A:277:SER")).run()
    assert not app.exception
    assert not any("No equivalent residue" in t.value for t in app.caption)
    assert any("compared with" in t.value for t in app.markdown)


def test_imported_and_additional_measurements_stay_separate(monkeypatch):
    observations = {("one", "pose-b"): [
        dict(method="analysis.posebusters", run="check", metrics=dict(posebusters_passed_all=False)),
        dict(method="pharmit_pose_match", run="match", metrics=dict(pharmit_fraction_matched=0)),
        dict(method="analysis.rosetta_fastrelax", run="relax", metrics=dict(rosetta_ligand_interface_reu=-4.5)),
    ]}
    app = _app(monkeypatch, observations=observations)
    _tab(app, "Quality")
    quality = next(t.value for t in app.dataframe if "Failed tests" in t.value)
    assert quality["PoseBusters"].fillna("—").tolist() == ["—", "Fail"]
    assert quality["Source"].tolist() == ["Imported", "check"]
    _tab(app, "Pharmacophore")
    features = next(t.value for t in app.dataframe if "Matched" in t.value)
    assert features.iloc[1]["Pharmit (%)"] == 0
    _tab(app, "Scores")
    followup = next(t.value for t in app.dataframe if "Analysis" in t.value)
    assert followup["Interface (REU)"].tolist() == [-4.5]


def test_score_selection_carries_to_analysis_until_cleared(monkeypatch):
    def plot(rows, focus, other, key):
        st.session_state.setdefault("selected-plot", key)
        if st.session_state["selected-plot"] == key:
            return {("A", "CO")}

    monkeypatch.setattr(workspace.ui, "_plot", plot)
    app = _app(monkeypatch)
    _tab(app, "Scores")
    assert any("Score selection" in t.value for t in app.markdown)
    _tab(app, "Analyze")
    assert any("Score selection" in t.value for t in app.markdown)
    assert "analyze pose-a" in [t.value for t in app.text]
    app.button(key=KEY+"-clear-plot").click().run()
    _tab(app, "Analyze")
    assert "analyze pose-b" in [t.value for t in app.text]
