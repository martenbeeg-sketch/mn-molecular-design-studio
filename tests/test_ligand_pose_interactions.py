import csv
import io
import json

from mn_molecular_design_studio.ligand_pose_contacts import pose_atoms, pose_contacts


def test_plip_atom_lines_use_the_saved_coordinates_and_keep_group_contacts():
    pdb = (
        "ATOM     11  NH1 ARG A  85       0.000   0.000   0.000  1.00 10.00           N\n"
        "ATOM     12  O   ARG A  85       0.000   0.700   0.000  1.00 10.00           O\n"
        "HETATM   29  O4  LIG L   1       3.100   0.000   0.000  1.00 10.00           O\n"
    )
    fields = json.dumps({"donoridx": "11", "acceptoridx": "29", "protisdon": "True"})
    data = io.StringIO()
    writer = csv.writer(data)
    writer.writerow(["interaction_type", "protein_chain", "protein_residue_number",
                     "protein_residue_name", "distance_angstrom", "native_fields_json"])
    writer.writerow(["Hydrogen bond", "A", "85", "ARG", 3.10, fields])
    writer.writerow(["Hydrogen bond", "A", "85", "ARG", 2.50, fields])
    writer.writerow(["Salt bridge", "A", "85", "ARG", 3.10, "{}"])
    writer.writerow(["Halogen bond", "A", "85", "ARG", 3.18,
                     json.dumps({"acc_idx": "12", "don_idx": "29", "sidechain": "False"})])
    exact, different_geometry, group, backbone = pose_contacts("plip", data.getvalue(), pose_atoms(pdb))
    assert exact.endpoints == (11, 29)
    assert (exact.protein_atom, exact.ligand_atom) == ("NH1", "O4")
    assert different_geometry.endpoints is None
    assert exact.protein_region == "SC"
    assert group.kind == "salt_bridge" and group.endpoints is None
    assert group.protein_region == "unassigned"
    assert backbone.endpoints == (12, 29) and backbone.protein_region == "BB"


def test_plip_salt_bridge_uses_the_reported_group_centers(tmp_path, monkeypatch):
    from mn_molecular_design_studio.engine.workflow_engine.app.components import molstar_viewer
    from mn_molecular_design_studio.engine.workflow_engine.tools.plip_report import read_plip_report, restore_plip_salt_bridges
    from mn_molecular_design_studio.ligand_pose_contacts import contact_diagram_data
    from mn_molecular_design_studio.ligand_pose_interactions_ui import _pose_view
    from mn_molecular_design_studio.md_atom_interactions import LigandDrawing, build_interaction_diagram
    from mn_molecular_design_studio.md_trajectory_interactions import contact_csv
    from mn_molecular_design_studio.quality_ui import render_ligand_pose_results

    pdb = (
        "ATOM      8  NE  ARG A  85       0.000   0.000   0.000  1.00 10.00           N\n"
        "ATOM      9  NH1 ARG A  85       0.000   1.000   0.000  1.00 10.00           N\n"
        "ATOM     10  NH2 ARG A  85       0.000  -1.000   0.000  1.00 10.00           N\n"
        "HETATM   12  O3  LIG L   1       4.000   0.600   0.000  1.00 10.00           O\n"
        "HETATM   13  O4  LIG L   1       4.000  -0.600   0.000  1.00 10.00           O\n"
    )
    report = tmp_path / "report.xml"
    report.write_text("""<report><bindingsite><interactions><salt_bridges><salt_bridge>
        <resnr>85</resnr><restype>ARG</restype><reschain>A</reschain><dist>4.00</dist>
        <prot_idx_list><idx>1</idx><idx>2</idx><idx>3</idx></prot_idx_list>
        <lig_idx_list><idx>4</idx><idx>5</idx></lig_idx_list>
        <protcoo><x>0</x><y>0</y><z>0</z></protcoo><ligcoo><x>4</x><y>0</y><z>0</z></ligcoo>
        </salt_bridge></salt_bridges></interactions></bindingsite></report>""")
    atoms = pose_atoms(pdb)
    rows = read_plip_report(report.read_bytes())
    contact, = pose_contacts("plip", contact_csv(rows), atoms, plip_archive_order=True)
    assert contact.protein_region == "SC" and contact.endpoints is None
    assert [atom.name for atom in contact.groups.protein_atoms] == ["NE", "NH1", "NH2"]
    assert [atom.name for atom in contact.groups.ligand_atoms] == ["O3", "O4"]
    assert contact.groups.centers == ((0.0, 0.0, 0.0), (4.0, 0.0, 0.0))

    stale, = pose_contacts("plip", contact_csv([{**rows[0], "distance_angstrom": "5.00"}]), atoms, plip_archive_order=True)
    assert stale.groups is None and stale.protein_region == "unassigned"

    monkeypatch.setattr("mn_molecular_design_studio.md_atom_interactions.ligand_drawing",
                        lambda *args, **kwargs: LigandDrawing("", {"O3": (300, 310), "O4": (320, 340)}, ""))
    diagram = build_interaction_diagram(contact_diagram_data([contact]))
    assert 'data-ligand-group="O3/O4" data-protein-group="NE/NH1/NH2"' in diagram.svg
    assert 'd="M 310.00,325.00' in diagram.svg
    assert "SC NE/NH1/NH2" in diagram.svg

    structures = []
    monkeypatch.setattr(molstar_viewer, "molstar_custom_component", lambda values, **kwargs: structures.extend(values))
    _pose_view(atoms, pdb, [contact], {contact.residue}, {contact.residue}, contact.residue, contact, "test")
    bridge, = structures[0].interaction_distances
    assert bridge["centers"] == contact.groups.centers
    assert bridge["atoms"] == (8, 9, 10, 12, 13)
    assert structures[0].interaction_focus["atoms"] == [8, 9, 10, 12, 13]

    fields = json.loads(rows[0]["native_fields_json"])
    fields.update(prot_idx_list="", lig_idx_list="", protcoo="", ligcoo="")
    legacy_csv = contact_csv([{**rows[0], "native_fields_json": json.dumps(fields)}])
    assert restore_plip_salt_bridges(legacy_csv, lambda: None) == legacy_csv
    manifest = json.dumps({"tool": "plip", "items": [{"id": "item_000000", "candidate_id": "selected"}]})
    item_path = "artifacts/analysis/item_000000"
    artifacts = {
        "artifacts/analysis/batch_manifest.json": manifest,
        f"{item_path}/interactions.csv": legacy_csv,
        f"{item_path}/prepared/item_000000.complex.pdb": pdb,
        f"{item_path}/native/item_000000/item_000000.complex_report.xml": report.read_text(),
    }

    def render(method, structure, data, **kwargs):
        recovered, = pose_contacts(method, data, pose_atoms(structure))
        assert recovered == contact

    monkeypatch.setattr("mn_molecular_design_studio.ligand_pose_interactions_ui.render_pose_interactions", render)
    assert render_ligand_pose_results(None, "plip", "saved",
                                     candidate_id="selected", artifact_loader=lambda path, *_: artifacts.get(path))


def test_docking_and_cofolding_inspectors_offer_plip(monkeypatch):
    from streamlit.testing.v1 import AppTest

    seen = []

    def score(pose_name, pose_bytes, selection, receptor_name, receptor_bytes, *, method):
        seen.append((pose_name, selection["smiles"], method))
        return "pdb", "pairs", selection["smiles"]

    monkeypatch.setattr("mn_molecular_design_studio.selected_pose_interactions_ui.selected_pose_contacts", score)
    monkeypatch.setattr("mn_molecular_design_studio.ligand_pose_interactions_ui.render_pose_interactions",
                        lambda *args, **kwargs: None)
    app = AppTest.from_string("""
from mn_molecular_design_studio.selected_pose_interactions_ui import render_docking_interactions, render_cofolding_interactions
render_docking_interactions("dock.sdf", b"dock", "receptor.pdb", b"receptor", "one", lambda: {
    "record_type": "compound_set", "compounds": [{"compound_id": "one", "smiles": "CCO"}],
}, key="dock")
render_cofolding_interactions("fold.cif", lambda: b"fold", {"raw_metadata": {"ligand_smiles": "CCO"}}, key="fold")
""").run()
    app.toggle[0].set_value(True).run()
    app.toggle[1].set_value(True).run()
    app.selectbox[0].set_value("plip").run()
    app.selectbox[1].set_value("plip").run()
    assert not app.exception
    assert seen[-2:] == [("dock.sdf", "CCO", "plip"), ("fold.cif", "CCO", "plip")]


def test_pair_focus_looks_across_the_contact_and_prefers_an_open_side():
    import numpy as np

    from mn_molecular_design_studio.ligand_pose_interactions_ui import _interaction_focus

    pdb = (
        "ATOM      1  N   SER A  85       0.000   0.000   0.000  1.00 10.00           N\n"
        "ATOM      2  CG  TRP A  86       1.500   0.000   3.000  1.00 10.00           C\n"
        "HETATM    3  O3  LIG L   1       3.000   0.000   0.000  1.00 10.00           O\n"
    )
    focus = _interaction_focus(pose_atoms(pdb), "A:85:SER", [{"atoms": (1, 3)}], [3], 7)
    assert focus["atoms"] == [1, 3] and focus["revision"] == 7
    direction = np.asarray(focus["direction"])
    assert abs(direction[0]) < 1e-8
    assert abs(direction @ np.asarray(focus["up"])) < 1e-8
    # A camera looking along -z would have the nearby TRP directly in front.
    assert direction[2] > -0.85


def test_contact_checkboxes_filter_linked_views_and_keep_valid_residue_focus(monkeypatch):
    import streamlit as st
    from streamlit.testing.v1 import AppTest

    from mn_molecular_design_studio import ligand_pose_interactions_ui as ui
    from mn_molecular_design_studio.ligand_pose_contacts import PoseContact

    arg, phe = "A:85:ARG", "A:86:PHE"
    contacts = [
        PoseContact("hydrogen_bond", "Hydrogen bond", arg, "NH1", "O4", 3.1, "PLIP"),
        PoseContact("salt_bridge", "Salt bridge", arg, "", "", 3.2, "PLIP"),
        PoseContact("pi", "Pi stacking", phe, "", "", 4.1, "PLIP"),
    ]
    monkeypatch.setattr(ui, "pose_contacts", lambda *args: contacts)

    def contact_map(data, key, on_residue_change):
        st.session_state["map_active"] = data["active"]
        st.session_state["map_residues"] = [node[0] for node in data["nodes"]]

        def click_residue():
            st.session_state[key] = {"residue": arg}
            on_residue_change()

        st.button("Select ARG85 on map", on_click=click_residue)

    def pocket(atoms, pdb, visible_contacts, pocket_residues, displayed_residues, residue, pair, key, **kwargs):
        st.session_state["viewer"] = ([contact.label for contact in visible_contacts], residue, pair, key)

    monkeypatch.setattr(ui, "_contact_map", contact_map)
    monkeypatch.setattr(ui, "_pose_view", pocket)
    app = AppTest.from_string("""
from mn_molecular_design_studio.ligand_pose_interactions_ui import render_pose_interactions
render_pose_interactions('plip', '', '', smiles='CCO', key='saved-pose',
                         numbering={'residues': {'A:85:ARG': 'A:277:ARG'}, 'reference_label': 'Saved source'})
""").run()

    assert not app.exception
    assert app.dataframe[0].value["Author residue"].iloc[0] == "A:277:ARG"
    assert all(checkbox.value for checkbox in app.checkbox)
    app.button[0].click().run()
    assert app.session_state["map_active"] == app.session_state["viewer"][1] == arg

    # A table-selected pair must never become a different row after filtering.
    app.session_state["saved-pose-focus"] = ("pair", contacts[0])
    next(box for box in app.checkbox if box.label == "Hydrogen bond").uncheck().run()
    assert list(app.dataframe[0].value["Interaction"]) == ["Salt bridge", "Pi stacking"]
    assert app.session_state["map_active"] == arg
    assert app.session_state["viewer"] == (["Salt bridge", "Pi stacking"], arg, None, "saved-pose-viewer")

    next(box for box in app.checkbox if box.label == "Salt bridge").uncheck().run()
    assert app.session_state["map_residues"] == [phe]
    assert app.session_state["viewer"] == (["Pi stacking"], "", None, "saved-pose-viewer")

    next(box for box in app.checkbox if box.label == "Pi stacking").uncheck().run()
    assert app.session_state["map_residues"] == []
    assert app.session_state["viewer"] == ([], "", None, "saved-pose-viewer")
    assert not app.exception
