"""Shared chart semantics, selection and contact inspection in the Data Browser."""
import json

from streamlit.testing.v1 import AppTest

from mn_molecular_design_studio import scope_interactions as sx, residue_charts as explorer
from mn_molecular_design_studio import scope_interactions_ui as ui
from mn_molecular_design_studio.ligand_pose_contacts import pose_atoms
from mn_molecular_design_studio.ligand_pose_interactions_ui import _interaction_focus, _viewer_pick
from test_scope_interactions import SITE, description
from test_small_molecule_scope import row, DATA


SC = ("A:7:SER", "hydrogen_bond", "SC")
BB = ("A:7:SER", "contact", "BB")
OTHER = ("A:1:ALA", "hydrophobic", "SC")


def test_pose_profile_counts_each_pose_once_and_excludes_unverifiable_negatives():
    rows = [row(candidate=str(i)) for i in range(7)]
    saved = {("one", "0"): description(SC, SC, BB), ("one", "1"): description(BB),
             ("one", "2"): description(SC, reference="other"), ("one", "3"): description(),
             ("one", "4"): description(OTHER), ("one", "5"): description(OTHER, SC)}
    profile = sx.ContactProfile([*rows, rows[0]], saved)
    assert profile.frequency(SITE) == (3, 4)
    assert profile.frequency(SITE, "contact") == (2, 3)
    assert profile.frequency(SITE, "hydrogen_bond") == (2, 4)
    assert profile.frequency(("author", "unknown", SITE[2])) == (0, 0)
    assert explorer.pose_rate(0, 0) == [None, ""]
    assert explorer.pose_rate(0, 3) == [0, "0/3"]
    assert profile.hits["one", "0"][SITE] == {"contact", "hydrogen_bond"}
    assert sx.ContactProfile(rows, saved, region="BB").frequency(SITE) == (2, 3)
    assert sx.ContactProfile(rows, saved, "hydrogen_bond", "SC").frequency(SITE) == (2, 4)


def test_matching_pose_prefers_the_measured_hit_over_other_replicates():
    rows = [row(candidate="1", preferred=True), row(candidate="2"), row(candidate="3")]
    saved = {("one", "1"): description(BB), ("one", "2"): description(SC)}
    assert sx.matching_pose(rows, saved, SITE, "hydrogen_bond", "SC") is rows[1]
    assert sx.matching_pose(rows, saved, SITE, "contact", "BB") is rows[0]
    assert sx.matching_pose(rows, {}, None, "", "") is None


def test_comparison_preserves_mixed_missing_and_measured_absence():
    a = dict(a="Present", b="Mixed", c="Absent", d="Present", e="Present")
    b = dict(a="Present", b="Present", c="Absent", d="Absent", f="Present")
    assert sx.paired_groups(a, b) == {"Both": {"a"}, "Mixed → Present": {"b"},
                                      "Neither": {"c"}, "Focus only": {"d"}}
    assert sx.consensus({1: a, 2: b, 3: {"a": "Present", "b": "Present", "d": "Present"}}) == (
        {"a", "b", "d"}, {"a"})


def test_pose_chart_filters_compounds_and_keeps_references_apart(monkeypatch):
    def capture(chart, columns, *, pick, **kwargs):
        import streamlit as st
        st.session_state["display"] = chart, columns
        st.button("Choose hydrogen bond", on_click=pick, args=(0, "hydrogen_bond"))
    monkeypatch.setattr(ui, "profile_chart", capture)
    app = AppTest.from_string("""
import streamlit as st
from mn_molecular_design_studio.scope_interactions_ui import filter_contacts
from test_scope_interactions import description
from test_small_molecule_scope import row
one, two, three = ("a", "one"), ("b", "two"), ("c", "three")
rows = {(k, "CO"): {} for k in ("A","B","C")}
lanes = {lane: [row(identity=i, candidate=i[0], run=lane[1]) for i in rows] for lane in [one, two, three]}
sc = ("A:7:SER", "hydrogen_bond", "SC")
bb = ("A:7:SER", "contact", "BB")
reports = {("one","A"):description(sc,bb),("one","B"):description(bb),
           ("two","A"):description(sc),("two","B"):description(),
           ("three","A"):description(sc,reference="other")}
result = filter_contacts(rows, lanes, {l:l[0] for l in lanes}, one, three, reports, {}, 'sample')
st.session_state["result"] = list(result[0]), result[2:]
""").run()
    assert not app.exception
    chart, columns = app.session_state["display"]
    assert chart[0][1:] == ([1, "2/2"], [[1,"2/2"], [.5,"1/2"]])
    assert columns == explorer.type_columns(["contact", "hydrogen_bond"])
    app.button[0].click().run()
    assert not app.exception
    assert app.session_state["result"] == ([("A", "CO")], (SITE, "hydrogen_bond", ""))
    assert next(box for box in app.selectbox if box.label.startswith("Compare with")).value is None
    app.segmented_control[0].set_value("Across runs").run()
    assert not app.exception
    chart, columns = app.session_state["display"]
    assert [c[0] for c in columns] == ["b"]
    assert chart[0][2] == [[.5, "1/2"]]


def test_molstar_pick_and_full_ligand_framing():
    event = {"residuePick": dict(eventId="event", chainId="A", residueNumber=7, insertionCode="B", residueName="SER")}
    assert _viewer_pick(json.dumps(event)) == _viewer_pick(event) == ("event", "A:7B:SER")
    assert _viewer_pick("invalid") is None
    atoms = pose_atoms(DATA.decode().replace("UNL", "LIG"))
    focus = _interaction_focus(atoms, "A:1:ALA", [{"atoms": (1, 10)}], [9, 10], 2, frame_ligand=True)
    assert set(focus["atoms"]) == {1, 9, 10}


def test_filtered_pose_keeps_unavailable_kind_and_links_a_3d_pick(monkeypatch):
    from mn_molecular_design_studio import ligand_pose_interactions_ui as pose
    from mn_molecular_design_studio.ligand_pose_contacts import PoseContact
    import streamlit as st

    contact = PoseContact("contact", "Geometric contact", "A:7:SER", "OG", "O1", 3.1, "distance only")
    monkeypatch.setattr(pose, "pose_contacts", lambda *args: [contact])
    monkeypatch.setattr(pose, "_pose_view", lambda *args, **kwargs: None)

    def capture(data, **kwargs):
        st.session_state["selected"] = data["active"]

    monkeypatch.setattr(pose, "_contact_map", capture)
    app = AppTest.from_string("""
from mn_molecular_design_studio.ligand_pose_interactions_ui import render_pose_interactions
render_pose_interactions("native_ligand_interactions", "", "", key="test", link_viewer=True,
                         initial_kind="hydrogen_bond")
""").run()
    assert not app.exception
    assert not app.checkbox[0].value and any("No recorded contacts" in i.value for i in app.info)
    app.session_state["test-viewer"] = json.dumps({"residuePick": dict(
        chainId="A", residueNumber=7, residueName="SER", eventId="pick")})
    app.checkbox[0].check().run()
    assert not app.exception
    assert app.session_state["selected"] == "A:7:SER"
